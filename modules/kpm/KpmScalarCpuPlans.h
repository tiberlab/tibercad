/* Internal CPU plan selection. Included only by KpmScalarCpu.cpp.
 * This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_SCALAR_CPU_PLANS_H
#define TC_KPM_SCALAR_CPU_PLANS_H
namespace {
struct StepWork {
  const CpuPlan& p;int tiles;const int *first,*last;int blocks,grain;
  const double *input,*past;double* output;std::size_t input_stride,past_stride,output_stride;
  double alpha,beta;double *inner,*norm;
  static void run(void* data,std::size_t index) {
    const auto& w=*static_cast<const StepWork*>(data);
    const int tile=index%w.tiles,block=(index/w.tiles)*w.grain;
    const auto partial=(static_cast<std::size_t>(block)*w.tiles+tile)*w.p.lanes;
    w.p.advance(w.first[tile]-1,w.last[tile],std::min(w.grain,w.blocks-block),w.p.lanes*w.tiles,
        w.input+block*w.input_stride,w.past+block*w.past_stride,w.output+block*w.output_stride,
        w.alpha,w.beta,w.inner+partial,w.norm+partial,w.input_stride,w.past_stride,w.output_stride,
        block+w.grain>=w.blocks?w.p.tail_size:0);
  }
  double execute() {
    const auto count=static_cast<std::size_t>(tiles)*((blocks+grain-1)/grain);
    if(auto* pool=kpm::cpu_tasks::context().pool)return pool->rows(count,run,this);
    for(std::size_t i=0;i<count;++i)run(this,i);
    return 0;
  }
};
template<class Add> void operator_row(const Matrix& h,int row,const Add& add) {
  if(h.pr)visit_row<true,false>(h,row,add);
  else if(h.mr)visit_row<false,true>(h,row,add);
  else visit_row<false,false>(h,row,add);
}
std::unique_ptr<FactorData> make_factors(CpuPlan& p,std::int64_t reserved,
    std::int64_t& edges,std::int64_t& count,std::int64_t& saved) {
  struct Entry {double re,im;int col,type,order;};
  std::size_t largest=0;
  for(int row=0;row<p.n;++row) {
    const auto size=p.h.pr?p.h.pr[row+1]-p.h.pr[row]:p.h.rows[row+1]-p.h.rows[row]+
        (p.h.mr?p.h.mr[row+1]-p.h.mr[row]:0);
    largest=std::max(largest,static_cast<std::size_t>(size));
  }
  const auto budget=static_cast<std::size_t>(kpm_cpu_pack_budget(reserved));
  const auto row_bytes=largest*sizeof(Entry);
  if(row_bytes>16u*1024u*1024u || p.storage_bytes+row_bytes>budget)return {};
  std::vector<Entry> row;row.reserve(largest);
  const auto collect=[&](int i) {
    row.clear();bool finite=true;int order=0;
    operator_row(p.h,i,[&](int col,double re,double im){
      if(!std::isfinite(re) || !std::isfinite(im)){finite=false;return;}
      if(re==0 && im==0)return;
      const bool negative=re<0 || (re==0 && im<0);
      if(negative){re=-re;im=-im;}
      row.push_back({re,im,negative?-(col+1):col+1,re==0?1:(im==0?0:2),order++});
    });
    std::sort(row.begin(),row.end(),[](const Entry& a,const Entry& b){
      if(a.type!=b.type)return a.type<b.type;
      if(a.re!=b.re)return a.re<b.re;
      if(a.im!=b.im)return a.im<b.im;
      return a.order<b.order;
    });
    return finite;
  };
  const auto same=[](const Entry& a,const Entry& b){return a.type==b.type && a.re==b.re && a.im==b.im;};
  for(int i=0;i<p.n;++i) {
    if(!collect(i))return {};
    edges+=row.size();
    for(std::size_t e=0;e<row.size();++e)
      if(!e || !same(row[e],row[e-1]))++count;
      else saved+=row[e].type==2?4:2;
  }
  if(!saved)return {};
  const auto bytes=static_cast<std::size_t>(edges)*4+static_cast<std::size_t>(count)*20+
      (static_cast<std::size_t>(p.n)*4+2)*4;
  if(p.storage_bytes+bytes+row_bytes>budget)return {};
  std::unique_ptr<FactorData> result(new FactorData);
  result->rows.resize(static_cast<std::size_t>(p.n)+1);result->cuts.resize(static_cast<std::size_t>(p.n)*3);
  result->starts.reserve(static_cast<std::size_t>(count)+1);result->columns.reserve(edges);
  result->re.reserve(count);result->im.reserve(count);
  for(int i=0;i<p.n;++i) {
    collect(i);result->rows[i]=result->re.size();
    std::size_t entry=0;
    for(int type=0;type<3;++type) {
      while(entry<row.size() && row[entry].type==type) {
        const auto key=row[entry];result->starts.push_back(result->columns.size());
        result->re.push_back(key.re);result->im.push_back(key.im);
        do {result->columns.push_back(row[entry++].col);}while(entry<row.size() && same(key,row[entry]));
      }
      result->cuts[3*static_cast<std::size_t>(i)+type]=result->re.size();
    }
  }
  result->rows[p.n]=result->re.size();result->starts.push_back(result->columns.size());
  result->edges=edges;result->saved_products=saved;result->bytes=bytes;
  return result;
}
template<int L> void bind_factors(CpuPlan& p) {
  p.factor_single=[](const Matrix& h,int n,int first,int last,const double* input,
      const double* past,double* output,double alpha,double beta,double* inner,double* norm){
    factor_portable<L>(h,n,first,last,L,input,past,output,alpha,beta,inner,norm);
  };
#ifdef KPM_CPU_AVX2
  if(avx2_available()) {
    p.factor_single=&factor_base_single<L>;p.factor_pair=&factor_base<L,2>;
    if(p.wide) {
      p.factor_single=&factor_wide_single<L>;p.factor_pair=&factor_wide<L,2>;p.factor_quad=&factor_wide<L,4>;
    }
  }
#endif
}
bool same_partials(const double* actual,const double* expected,std::size_t count) {
  for(std::size_t i=0;i<count;++i)if(!std::isfinite(actual[i]) || !std::isfinite(expected[i]) ||
      std::abs(actual[i]-expected[i])>1e-10*std::max(1.0,std::abs(expected[i])))return false;
  return true;
}
void sample_vector(const CpuPlan& p,const double* vector,std::size_t stride,double* sample) {
  const int count=std::min(p.n,16);
  const auto plane=static_cast<std::size_t>(p.n)*p.lanes;
  for(int point=0;point<count;++point) {
    const int row=count==1?0:static_cast<int>(static_cast<std::size_t>(point)*(p.n-1)/(count-1));
    for(int probe=0;probe<p.width;++probe) {
      const auto offset=static_cast<std::size_t>(probe/p.lanes)*stride+static_cast<std::size_t>(row)*p.lanes+probe%p.lanes;
      const auto at=2*(static_cast<std::size_t>(point)*p.width+probe);
      sample[at]=vector[offset];sample[at+1]=vector[offset+plane];
    }
  }
}
// Two-step temporal blocking, without halo recomputation. A second-step block
// becomes ready only after ALL first-step blocks supplying its rows have joined.
// This is an algebraic dependency graph, not an assumption about ETB geometry.
// Related level-blocking approach: Alappat et al., IEEE TPDS (2022),
// doi:10.1109/TPDS.2022.3223512, arXiv:2205.01598. No RACE library dependency.
struct TemporalState {
  struct Buffer {double* data;std::size_t stride;};
  CpuPlan& p;int tiles,blocks,allocated,grain,groups,aggregate,coarse;
  std::vector<int> first,last,degree,reverse_rows,reverse_edges,pending;
  std::vector<std::size_t> second_ready;
  std::vector<double> scratch;
  std::size_t nodes=0,next_first=0,partial_capacity=0;
  Buffer current{},past{},next{},first_past{};double *inner=nullptr,*norm=nullptr;double alpha=1,beta=0;
  double setup_seconds=0,pilot_seconds=0;
  TemporalState(CpuPlan& plan,int t,const int* begin,const int* end,int b,int allocated_blocks):
      p(plan),tiles(t),blocks(b),allocated(allocated_blocks),grain(plan.group_width()),groups((b+grain-1)/grain),
      aggregate(1),coarse(t),first(begin,begin+t),last(end,end+t) {
    const auto workers=kpm::cpu_tasks::context().pool->workers()+1;
    const auto target=std::max(1,4*workers/groups);
    aggregate=1+(tiles-1)/target;coarse=1+(tiles-1)/aggregate;
    nodes=static_cast<std::size_t>(coarse)*groups;
    partial_capacity=static_cast<std::size_t>(p.lanes)*tiles*allocated;
  }
  bool build(std::size_t budget) {
    // Bound the worst-case dense block graph before allocating adjacency data.
    const auto graph_bound=static_cast<std::size_t>(coarse)*coarse*8+
        static_cast<std::size_t>(p.n)*4+nodes*(sizeof(int)+sizeof(std::size_t))+coarse*48+
        static_cast<std::size_t>(tiles)*8+256;
    if(graph_bound>budget)return false;
    std::vector<int> owner(p.n),mark(coarse,-1);
    for(int tile=0;tile<tiles;++tile)for(int row=first[tile]-1;row<last[tile];++row)owner[row]=tile/aggregate;
    std::vector<std::vector<int>> dependencies(coarse);
    degree.resize(coarse);reverse_rows.assign(static_cast<std::size_t>(coarse)+1,0);
    for(int block=0;block<coarse;++block) {
      auto& dep=dependencies[block];dep.push_back(block);mark[block]=block;
      const int begin=first[block*aggregate]-1,end=last[std::min(tiles,(block+1)*aggregate)-1];
      for(int row=begin;row<end;++row)operator_row(p.h,row,[&](int col,double re,double im){
        if(re==0 && im==0)return;
        const int from=owner[col];if(mark[from]!=block){mark[from]=block;dep.push_back(from);}
      });
      degree[block]=dep.size();for(int from:dep)++reverse_rows[from+1];
    }
    for(int i=0;i<coarse;++i)reverse_rows[i+1]+=reverse_rows[i];
    reverse_edges.resize(reverse_rows.back());auto cursor=reverse_rows;
    for(int i=0;i<coarse;++i)for(int from:dependencies[i])reverse_edges[cursor[from]++]=i;
    pending.resize(nodes);second_ready.reserve(nodes);
    return true;
  }
  void reset() {
    next_first=0;second_ready.clear();
    for(int block=0;block<coarse;++block)for(int group=0;group<groups;++group)
      pending[static_cast<std::size_t>(block)*groups+group]=degree[block];
  }
  static bool ready(void* data) {
    const auto& w=*static_cast<const TemporalState*>(data);return w.next_first<w.nodes || !w.second_ready.empty();
  }
  static std::size_t claim(void* data) {
    auto& w=*static_cast<TemporalState*>(data);
    if(w.second_ready.empty())return w.next_first++;
    const auto node=w.second_ready.back();w.second_ready.pop_back();return node+w.nodes;
  }
  static void complete(void* data,std::size_t node) {
    auto& w=*static_cast<TemporalState*>(data);
    if(node>=w.nodes)return;
    const auto block=node/w.groups,group=node%w.groups;
    for(int e=w.reverse_rows[block];e<w.reverse_rows[block+1];++e) {
      const auto dependent=static_cast<std::size_t>(w.reverse_edges[e])*w.groups+group;
      if(--w.pending[dependent]==0)w.second_ready.push_back(dependent);
    }
  }
  static void run(void* data,std::size_t index) {
    auto& w=*static_cast<TemporalState*>(data);
    const bool second=index>=w.nodes;
    const auto node=second?index-w.nodes:index;
    const int super=node/w.groups,block=(node%w.groups)*w.grain;
    const auto input=second?w.next:w.current,previous=second?w.current:w.first_past,output=second?w.past:w.next;
    const auto slot=second?w.partial_capacity:0;
    for(int tile=super*w.aggregate;tile<std::min(w.tiles,(super+1)*w.aggregate);++tile) {
      const auto partial=(static_cast<std::size_t>(block)*w.tiles+tile)*w.p.lanes+slot;
      w.p.advance(w.first[tile]-1,w.last[tile],std::min(w.grain,w.blocks-block),w.p.lanes*w.tiles,
          input.data+block*input.stride,previous.data+block*previous.stride,output.data+block*output.stride,
          second?2:w.alpha,second?-1:w.beta,w.inner+partial,w.norm+partial,
          input.stride,previous.stride,output.stride,block+w.grain>=w.blocks?w.p.tail_size:0);
    }
  }
  double pair(Buffer c,Buffer previous,Buffer spare,Buffer old,double a,double b,double* dots,double* squares) {
    current=c;past=previous;next=spare;first_past=old;alpha=a;beta=b;inner=dots;norm=squares;reset();
    return kpm::cpu_tasks::context().pool->rows(2*nodes,run,this,0,ready,claim,complete);
  }
  double baseline(Buffer c,Buffer previous,Buffer spare,Buffer old,double* dots,double* squares) {
    // Pilot q0 remains read-only in both baseline and dependency-graph passes.
    StepWork one{p,tiles,first.data(),last.data(),blocks,grain,c.data,old.data,spare.data,
        c.stride,old.stride,spare.stride,2,-1,dots,squares};
    StepWork two{p,tiles,first.data(),last.data(),blocks,grain,spare.data,c.data,previous.data,
        spare.stride,c.stride,previous.stride,2,-1,dots+partial_capacity,squares+partial_capacity};
    return one.execute()+two.execute();
  }
  void reduce(int step,int orders,int slot,double trace,double* moments,double* dots,double* squares) const {
    // Same tile order per RHS as Fortran reduce_soa, independent of task order.
    for(int block=0;block<blocks;++block) {
      double dot[8]{},square[8]{};
      for(int tile=0;tile<tiles;++tile)for(int lane=0;lane<p.lanes;++lane) {
        const auto at=(static_cast<std::size_t>(block)*tiles+tile)*p.lanes+lane+slot*partial_capacity;
        dot[lane]+=dots[at];square[lane]+=squares[at];
      }
      for(int lane=0;lane<std::min(p.lanes,p.width-block*p.lanes);++lane) {
        auto* result=moments+static_cast<std::size_t>(block*p.lanes+lane)*orders;
        result[2*step-1]=step==1?dot[lane]:2*dot[lane]-result[1];
        if(step<=(orders-1)/2)result[2*step]=2*square[lane]-trace;
      }
    }
  }
};
std::shared_ptr<TemporalState> make_temporal(CpuPlan& p,int tiles,const int* first,const int* last,
    int blocks,int allocated,int orders,std::int64_t reserved,const double* input,double* previous,
    double* inner,double* norm) {
  const double setup=kpm_wall_seconds();
  const auto plane=static_cast<std::size_t>(p.n)*p.lanes;
  const auto used=static_cast<std::size_t>(p.lanes)*tiles*blocks;
  const auto scratch_bytes=plane*2*blocks*sizeof(double);
  const auto sample_count=static_cast<std::size_t>(2)*std::min(p.n,16)*p.width;
  const auto pilot_bytes=(used*4+sample_count*4)*sizeof(double);
  const auto budget=static_cast<std::size_t>(kpm_cpu_workspace_budget());
  const auto memory=static_cast<std::size_t>(reserved);
  if(orders<512 || memory>budget || scratch_bytes+pilot_bytes>budget-memory) {
    kpm_profile_cpu_temporal(4,0,0,kpm_wall_seconds()-setup,0,0);return {};
  }
  const auto spare=budget-memory-scratch_bytes-pilot_bytes;
  std::shared_ptr<TemporalState> result(new TemporalState(p,tiles,first,last,blocks,allocated));
  if(!result->build(std::min<std::size_t>(16u*1024u*1024u,spare))) {
    kpm_profile_cpu_temporal(4,0,0,kpm_wall_seconds()-setup,0,0);return {};
  }
  result->scratch.assign(plane*2*blocks,0.0);
  std::vector<double> reference(used*4),samples(sample_count*4);
  const TemporalState::Buffer current{const_cast<double*>(input),plane*4},past{previous,plane*4},next{result->scratch.data(),plane*2};
  double numeric[2]{HUGE_VAL,HUGE_VAL},elapsed[2]{HUGE_VAL,HUGE_VAL};bool valid=true;
  result->setup_seconds=kpm_wall_seconds()-setup;const double tune=kpm_wall_seconds();
  for(int trial=0;trial<4;++trial) {
    const int mode=trial==0 || trial==3?0:1;
    // Exercise both stride arrangements and a nonzero previous-vector term,
    // while q0 remains read-only. Scratch starts from the same q0 each pass.
    for(int block=0;block<blocks;++block)for(int component=0;component<2;++component)
      std::copy_n(input+block*plane*4+component*plane,plane,
          result->scratch.data()+block*plane*2+component*plane);
    const auto out_past=trial<2?past:next,out_next=trial<2?next:past;
    const auto began=kpm_wall_seconds();
    const auto work=mode?result->pair(current,out_past,out_next,next,2,-1,inner,norm):
        result->baseline(current,out_past,out_next,next,inner,norm);
    elapsed[mode]=std::min(elapsed[mode],kpm_wall_seconds()-began);numeric[mode]=std::min(numeric[mode],work);
    sample_vector(p,out_next.data,out_next.stride,samples.data()+sample_count*2);
    sample_vector(p,out_past.data,out_past.stride,samples.data()+sample_count*3);
    if(!mode)std::copy_n(samples.data()+sample_count*2,sample_count*2,samples.data());
    else valid=valid && same_partials(samples.data()+sample_count*2,samples.data(),sample_count*2);
    for(int slot=0;slot<2;++slot) {
      const auto offset=slot*result->partial_capacity;
      if(!mode) {
        std::copy_n(inner+offset,used,reference.data()+slot*2*used);
        std::copy_n(norm+offset,used,reference.data()+(slot*2+1)*used);
      } else valid=valid && same_partials(inner+offset,reference.data()+slot*2*used,used) &&
          same_partials(norm+offset,reference.data()+(slot*2+1)*used,used);
    }
  }
  result->pilot_seconds=kpm_wall_seconds()-tune;
  // Numeric worker time removes other-K helping from the score. Require a
  // wall-time gain too, so less parallelism or readiness overhead cannot win.
  if(!valid || !(numeric[1]<0.97*numeric[0] && elapsed[1]<0.97*elapsed[0])) {
    kpm_profile_cpu_temporal(valid?2:3,0,0,result->setup_seconds,result->pilot_seconds,scratch_bytes);return {};
  }
  return result;
}
} // namespace
extern "C" void kpm_cpu_plan_width(void* handle,int width) {
  if(!handle)return;
  auto& p=*static_cast<CpuPlan*>(handle);
  if(width!=p.width)p.temporal.reset();
  p.width=width;p.tail_size=width%p.lanes;
  p.use_tail=width==p.optimized_width && p.selected_tail;
  if(width==p.optimized_width) {
    p.use_factor=p.selected_factor && static_cast<bool>(p.factors);p.h.factors=p.use_factor?p.factors.get():nullptr;
  }
}
extern "C" void kpm_cpu_plan_optimize(void* handle,int tiles,const int* first,const int* last,int blocks,int allocated,
    int orders,std::int64_t reserved,const double* input,double* previous,double* inner,double* norm) {
  auto& p=*static_cast<CpuPlan*>(handle);
  if(!kpm::cpu_tasks::context().pool || orders<512 || p.guard_fallback)return;
  if(p.optimized_width==p.width) {
    // Same prepared H, ISA, row tiles and RHS shape: reuse immutable metadata
    // and the selected schedules. q0/RNG still belong to the current batch.
    kpm_profile_cpu_plan_cache();kpm_profile_cpu_tail(p.width,blocks*p.lanes,p.use_tail);return;
  }
  try {
    const auto sample_count=static_cast<std::size_t>(2)*std::min(p.n,16)*p.width;
    const auto workspace=static_cast<std::size_t>(kpm_cpu_workspace_budget());
    if(static_cast<std::size_t>(reserved)>workspace || sample_count*2*sizeof(double)>workspace-static_cast<std::size_t>(reserved))return;
    double setup=0;std::int64_t edges=0,groups=0,saved=0;const bool inspect=!p.factor_inspected;
    if(inspect) {
      const auto began=kpm_wall_seconds();p.factors=make_factors(p,reserved,edges,groups,saved);
      p.factor_inspected=true;setup=kpm_wall_seconds()-began;
    }
    if(p.factors){if(p.lanes==8)bind_factors<8>(p);else bind_factors<4>(p);}
    const auto stride=static_cast<std::size_t>(p.n)*p.lanes*4;
    const auto count=static_cast<std::size_t>(p.lanes)*tiles*blocks;
    const auto reference_offset=static_cast<std::size_t>(p.lanes)*tiles*allocated;
    auto* reference_inner=inner+reference_offset;auto* reference_norm=norm+reference_offset;
    std::vector<double> samples(sample_count*2);
    double times[4]{HUGE_VAL,HUGE_VAL,HUGE_VAL,HUGE_VAL};bool valid[4]{true,true,true,true};
    const double began=kpm_wall_seconds();
    for(int trial=0;trial<8;++trial) {
      const int mode=trial<4?trial:7-trial;
      if((mode&1) && !p.tail_size)continue;
      if((mode&2) && !p.factors)continue;
      p.use_tail=(mode&1)!=0;p.use_factor=(mode&2)!=0;p.h.factors=p.use_factor?p.factors.get():nullptr;
      StepWork work{p,tiles,first,last,blocks,p.group_width(),input,previous,previous,
          stride,stride,stride,1,0,inner,norm};
      times[mode]=std::min(times[mode],work.execute());
      sample_vector(p,previous,stride,samples.data()+sample_count);
      if(!mode){
        std::copy_n(inner,count,reference_inner);std::copy_n(norm,count,reference_norm);
        std::copy_n(samples.data()+sample_count,sample_count,samples.data());
      } else valid[mode]=valid[mode] && same_partials(inner,reference_inner,count) &&
          same_partials(norm,reference_norm,count) && same_partials(samples.data()+sample_count,samples.data(),sample_count);
    }
    int chosen=0;for(int mode=1;mode<4;++mode)if(valid[mode] && times[mode]<0.97*times[chosen])chosen=mode;
    p.use_tail=(chosen&1)!=0;p.use_factor=(chosen&2)!=0;p.h.factors=p.use_factor?p.factors.get():nullptr;
    const double tuning=kpm_wall_seconds()-began;
    if(inspect)kpm_profile_cpu_factor(edges,groups,saved,p.use_factor,setup,0);
    kpm_profile_cpu_options(tuning);
    if(!p.use_factor)p.factors.reset();
    kpm_profile_cpu_tail(p.width,blocks*p.lanes,p.use_tail);
    std::vector<double>().swap(samples);
    try {p.temporal=make_temporal(p,tiles,first,last,blocks,allocated,orders,reserved,input,previous,inner,norm);}
    catch(...){p.temporal.reset();kpm_profile_cpu_temporal(4,0,0,0,0,0);}
    p.optimized_width=p.width;p.selected_tail=p.use_tail;p.selected_factor=p.use_factor;
  }catch(...) {
    // Optional plans never change q0, RNG, requested moments or projector order.
    p.use_tail=false;p.use_factor=false;p.h.factors=nullptr;p.temporal.reset();
  }
}
extern "C" int kpm_cpu_plan_recur(void* handle,int orders,double trace,double* input,double* previous,
    double* inner,double* norm,double* moments,double* reduction_seconds) {
  auto& p=*static_cast<CpuPlan*>(handle);if(!p.temporal)return 0;
  auto& w=*p.temporal;
  const auto plane=static_cast<std::size_t>(p.n)*p.lanes;
  TemporalState::Buffer current{input,plane*4},past{previous,plane*4},next{w.scratch.data(),plane*2};
  const int steps=orders/2;int step=1;std::int64_t pairs=0;double reducing=0;
  for(;step+1<=steps;step+=2) {
    w.pair(current,past,next,past,step==1?1:2,step==1?0:-1,inner,norm);
    const auto began=kpm_wall_seconds();w.reduce(step,orders,0,trace,moments,inner,norm);
    w.reduce(step+1,orders,1,trace,moments,inner,norm);reducing+=kpm_wall_seconds()-began;
    const auto old=current;current=past;past=next;next=old;++pairs;
  }
  if(step<=steps) {
    StepWork work{p,w.tiles,w.first.data(),w.last.data(),w.blocks,w.grain,current.data,past.data,next.data,
        current.stride,past.stride,next.stride,step==1?1.0:2.0,step==1?0.0:-1.0,inner,norm};
    work.execute();const auto began=kpm_wall_seconds();w.reduce(step,orders,0,trace,moments,inner,norm);
    reducing+=kpm_wall_seconds()-began;
  }
  *reduction_seconds=reducing;
  kpm_profile_cpu_temporal(1,pairs,pairs*2*w.tiles*w.groups,w.setup_seconds,w.pilot_seconds,w.scratch.size()*sizeof(double));
  w.setup_seconds=0;w.pilot_seconds=0;
  return 1;
}
#endif
