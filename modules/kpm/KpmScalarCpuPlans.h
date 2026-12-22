/*
 * This file is part of the tiberCAD module kpm.
 *
 * tiberCAD modules are licensed under the GNU General Public License v3.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published
 * by the Free Software Foundation, either version 3 of the License,
 * or (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file KpmScalarCpuPlans.h
 * \brief Preparation and validation of CPU scalar kernel plans.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

/* Internal CPU plan selection. Included only by KpmScalarCpu.cpp.
 */
#ifndef TC_KPM_SCALAR_CPU_PLANS_H
#define TC_KPM_SCALAR_CPU_PLANS_H
namespace {
struct StepWork {
  const CpuPlan& p;int tiles;const int *first,*last;int blocks,grain;
  const double* input;double* previous;double alpha,beta;double *inner,*norm;
  static void run(void* data,std::size_t index) {
    const auto& w=*static_cast<const StepWork*>(data);
    const int tile=index%w.tiles,block=(index/w.tiles)*w.grain;
    const auto vectors=static_cast<std::size_t>(block)*w.p.n*w.p.lanes*4;
    const auto partial=(static_cast<std::size_t>(block)*w.tiles+tile)*w.p.lanes;
    w.p.advance(w.first[tile]-1,w.last[tile],std::min(w.grain,w.blocks-block),w.p.lanes*w.tiles,
        w.input+vectors,w.previous+vectors,w.alpha,w.beta,w.inner+partial,w.norm+partial,
        block+w.grain>=w.blocks?w.p.tail_size:0);
  }
  double execute() {
    const auto count=static_cast<std::size_t>(tiles)*((blocks+grain-1)/grain);
    return kpm::cpu_tasks::context().pool->rows(count,run,this);
  }
};
template<class Add> void operator_row(const Matrix& h,int row,const Add& add) {
  if(h.pr)visit_row<true,false>(h,row,add);
  else if(h.mr)visit_row<false,true>(h,row,add);
  else visit_row<false,false>(h,row,add);
}
// Screen bounded, evenly spaced rows before sorting or packing the full H.
// A sub-percent arithmetic opportunity cannot justify extra sums/metadata.
std::unique_ptr<FactorData> make_factors(CpuPlan& p,std::int64_t reserved,
    std::int64_t& edges,std::int64_t& count,std::int64_t& saved) {
  constexpr double minimum_saving=0.05;
  constexpr std::size_t row_budget=64u*1024u;
  struct Entry {double re,im;int col,type,order;};
  const auto budget=static_cast<std::size_t>(kpm_cpu_pack_budget(reserved));
  if(p.storage_bytes+row_budget>budget){kpm_profile_cpu_factor_screen(0,0,0,2);return {};}
  std::vector<Entry> row;row.reserve(row_budget/sizeof(Entry));
  const auto collect=[&](int i) {
    const auto size=p.h.pr?p.h.pr[i+1]-p.h.pr[i]:p.h.rows[i+1]-p.h.rows[i]+
        (p.h.mr?p.h.mr[i+1]-p.h.mr[i]:0);
    if(static_cast<std::size_t>(size)>row_budget/sizeof(Entry))return false;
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
  std::int64_t sample_edges=0,sample_products=0,sample_saved=0;
  const int samples=std::min(p.n,128);
  for(int point=0;point<samples && sample_edges<65536;++point) {
    const int i=samples==1?0:static_cast<int>(static_cast<std::size_t>(point)*(p.n-1)/(samples-1));
    if(!collect(i)){kpm_profile_cpu_factor_screen(sample_edges,sample_products,sample_saved,2);return {};}
    sample_edges+=row.size();
    for(std::size_t e=0;e<row.size();++e) {
      const int products=row[e].type==2?4:2;sample_products+=products;
      if(e && same(row[e],row[e-1]))sample_saved+=products;
    }
  }
  const bool promising=sample_products && sample_saved>=minimum_saving*sample_products;
  kpm_profile_cpu_factor_screen(sample_edges,sample_products,sample_saved,promising?1:0);
  if(!promising)return {};
  std::int64_t products=0;
  for(int i=0;i<p.n;++i) {
    if(!collect(i)){edges=count=saved=0;return {};}
    edges+=row.size();
    for(std::size_t e=0;e<row.size();++e) {
      const int work=row[e].type==2?4:2;products+=work;
      if(!e || !same(row[e],row[e-1]))++count;
      else saved+=work;
    }
  }
  if(!products || saved<minimum_saving*products)return {};
  const auto bytes=static_cast<std::size_t>(edges)*4+static_cast<std::size_t>(count)*20+
      (static_cast<std::size_t>(p.n)*4+2)*4;
  if(p.storage_bytes+bytes+row_budget>budget)return {};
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
      double* previous,double alpha,double beta,double* inner,double* norm){
    factor_portable<L>(h,n,first,last,L,input,previous,alpha,beta,inner,norm);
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
void sample_vector(const CpuPlan& p,const double* vector,std::size_t stride,double* sample,int width) {
  const int count=std::min(p.n,16);
  const auto plane=static_cast<std::size_t>(p.n)*p.lanes;
  for(int point=0;point<count;++point) {
    const int row=count==1?0:static_cast<int>(static_cast<std::size_t>(point)*(p.n-1)/(count-1));
    for(int probe=0;probe<width;++probe) {
      const auto offset=static_cast<std::size_t>(probe/p.lanes)*stride+static_cast<std::size_t>(row)*p.lanes+probe%p.lanes;
      const auto at=2*(static_cast<std::size_t>(point)*width+probe);
      sample[at]=vector[offset];sample[at+1]=vector[offset+plane];
    }
  }
}
// Test only the affected work. Tail pilots never sweep unchanged full blocks.
// Both opposite-order rounds must win, and remaining recurrence work must
// repay pilot + serial setup cost with a safety margin.
bool worthwhile_variant(CpuPlan& p,StepWork work,int allocated,int orders,int probes,
    bool factor,double setup_seconds) {
  const auto count=static_cast<std::size_t>(p.lanes)*work.tiles*work.blocks;
  const auto reference_offset=static_cast<std::size_t>(p.lanes)*work.tiles*allocated;
  auto* reference_inner=work.inner+reference_offset;auto* reference_norm=work.norm+reference_offset;
  const auto sample_count=static_cast<std::size_t>(2)*std::min(p.n,16)*probes;
  std::vector<double> samples(sample_count*2);
  const auto stride=static_cast<std::size_t>(p.n)*p.lanes*4;
  double numeric[2][2]{};bool valid=true;
  for(int trial=0;trial<4;++trial) {
    const int mode=trial==0 || trial==3?0:1,round=trial<2?0:1;
    if(factor){p.use_factor=mode!=0;p.h.factors=p.use_factor?p.factors.get():nullptr;}
    else p.use_tail=mode!=0;
    numeric[mode][round]=work.execute();
    sample_vector(p,work.previous,stride,samples.data()+sample_count,probes);
    if(!mode) {
      std::copy_n(work.inner,count,reference_inner);std::copy_n(work.norm,count,reference_norm);
      std::copy_n(samples.data()+sample_count,sample_count,samples.data());
    } else valid=valid && same_partials(work.inner,reference_inner,count) &&
        same_partials(work.norm,reference_norm,count) && same_partials(samples.data()+sample_count,samples.data(),sample_count);
  }
  const double baseline=0.5*(numeric[0][0]+numeric[0][1]);
  const double candidate=0.5*(numeric[1][0]+numeric[1][1]);
  const double spent=2*(baseline+candidate)+setup_seconds*(kpm::cpu_tasks::context().pool->workers()+1);
  const bool chosen=valid && numeric[1][0]<0.97*numeric[0][0] && numeric[1][1]<0.97*numeric[0][1] &&
      (orders/2)*(baseline-candidate)>2*spent;
  if(factor){p.use_factor=chosen;p.h.factors=chosen?p.factors.get():nullptr;}
  else p.use_tail=chosen;
  return chosen;
}
} // namespace
extern "C" void kpm_cpu_plan_width(void* handle,int width) {
  if(!handle)return;
  auto& p=*static_cast<CpuPlan*>(handle);p.width=width;p.tail_size=width%p.lanes;
  p.use_tail=width==p.optimized_width && p.selected_tail;
  p.use_factor=width==p.optimized_width && p.selected_factor && static_cast<bool>(p.factors);
  p.h.factors=p.use_factor?p.factors.get():nullptr;
}
extern "C" void kpm_cpu_plan_optimize(void* handle,int tiles,const int* first,const int* last,int blocks,int allocated,
    int orders,std::int64_t reserved,const double* input,double* previous,double* inner,double* norm) {
  auto& p=*static_cast<CpuPlan*>(handle);
  if(!kpm::cpu_tasks::context().pool || orders<512 || p.guard_fallback)return;
  if(p.optimized_width==p.width) {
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
    p.use_tail=false;p.use_factor=false;p.h.factors=nullptr;
    const auto began=kpm_wall_seconds();bool tested=false;
    if(p.factors) {
      if(p.lanes==8)bind_factors<8>(p);else bind_factors<4>(p);
      StepWork work{p,tiles,first,last,blocks,p.group_width(),input,previous,1,0,inner,norm};
      worthwhile_variant(p,work,allocated,orders,p.width,true,setup);tested=true;
    }
    // Splitting a paired/quad group or a 3/5/6/7-wide remainder repeats CSR
    // traversal. Only a separate 1/2/4-RHS block removes work without that cost.
    const bool simple_tail=p.tail_size==1 || p.tail_size==2 || p.tail_size==4;
    if(simple_tail && (blocks-1)%p.group_width()==0) {
      const int block=blocks-1;
      const auto vectors=static_cast<std::size_t>(block)*p.n*p.lanes*4;
      const auto partial=static_cast<std::size_t>(block)*tiles*p.lanes;
      StepWork work{p,tiles,first,last,1,1,input+vectors,previous+vectors,1,0,inner+partial,norm+partial};
      worthwhile_variant(p,work,allocated,orders,p.tail_size,false,0);tested=true;
    }
    const auto tuning=tested?kpm_wall_seconds()-began:0;
    if(inspect)kpm_profile_cpu_factor(edges,groups,saved,p.use_factor,setup,0);
    kpm_profile_cpu_options(tuning);
    if(!p.use_factor)p.factors.reset();
    kpm_profile_cpu_tail(p.width,blocks*p.lanes,p.use_tail);
    p.optimized_width=p.width;p.selected_tail=p.use_tail;p.selected_factor=p.use_factor;
  }catch(...) {
    p.use_tail=false;p.use_factor=false;p.h.factors=nullptr;
  }
}
#endif
