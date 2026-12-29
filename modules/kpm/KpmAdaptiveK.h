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
 * \file KpmAdaptiveK.h
 * \brief Adaptive reciprocal-space quadrature for optical spectra.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_ADAPTIVE_K_H
#define TC_KPM_ADAPTIVE_K_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iterator>
#include <limits>
#include <list>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace kpm {
// Nested 1D adaptive integration of optical/auxiliary spectrum vectors.
// Based on Van Munoz et al., PRB 111, 195162 (2025), Sec. III C / App. A.
// The work scheduler is a KPM adaptation: retain a complete nested rule and
// refine its largest global error contributions per estimated evaluation cost.
// Quadrature estimates do not bound stochastic, Jackson or energy-bin error.
class AdaptiveK {
 public:
  using Point=std::array<double,3>;
  using Values=std::vector<double>;
  using Evaluate=std::function<std::vector<Values>(const std::vector<Point>&)>;
  struct Group {
    std::size_t first,count;
    double tolerance;
    bool control=true;
    // Optional positive component weights change the error norm, never samples.
    Values weights{};
  };
  struct Snapshot {
    const Values& value;
    const Values& error;
    std::size_t evaluations,active_k_points,refinements;
    bool finished=false,converged=false;
    std::string reason{};
  };
  // Called once per complete rule, before choosing its next refinement.
  // Return false to require further stability checks even if errors are small.
  using Controller=std::function<bool(const Snapshot&,std::vector<Group>&)>;
  // A false return requests a graceful stop at the current complete rule.
  using Observer=std::function<bool(const Snapshot&)>;
  struct Result {
    Values value,error;
    std::size_t evaluations=0,cache_hits=0,active_k_points=0,refinements=0;
    std::array<std::size_t,3> axis_refinements{};
    std::vector<double> group_relative_errors;
    bool converged=false;
    std::string reason;
  };
  struct BoundsChanged : std::runtime_error {
    BoundsChanged():std::runtime_error("IAI spectral interval expansion required."){}
  };
 private:
  // Embedded G3/K7, degree 5/11. Positive Kronrod weights preserve the unit
  // normalized reciprocal-cell measure. The initial nested rule has 343 nodes.
  inline static constexpr std::array<double,7> node_{
      -0.9604912687080202834,-0.7745966692414833770,-0.4342437493468025580,
       0.0,0.4342437493468025580,0.7745966692414833770,0.9604912687080202834};
  inline static constexpr std::array<double,7> kronrod_{
      0.1046562260264672652,0.2684880898683334407,0.4013974147759622229,
      0.4509165386584741423,0.4013974147759622229,0.2684880898683334407,0.1046562260264672652};
  inline static constexpr std::array<double,7> gauss_{
      0.0,5.0/9,0.0,8.0/9,0.0,5.0/9,0.0};
  // Memory is counted in spectrum-vector equivalents (plus caller-reserved
  // metadata overhead). 343 leaves + 57 nodes * (2+3) vectors = 628.
  inline static constexpr std::size_t scratch_units_=32,initial_units_=628;
  struct Estimate {Values value,error;};
  struct Integral;
  struct Panel;
  using SharedValues=std::shared_ptr<const Values>;
  struct Sample {
    std::unique_ptr<Integral> child;
    SharedValues leaf;
  };
  struct Panel {
    double lo=0,hi=0;
    int depth=0;
    std::array<Sample,7> sample;
    Estimate estimate;
    Values local_error;
  };
  struct Integral {
    int axis=0;
    Point prefix{};
    Integral* parent=nullptr;
    Panel* parent_panel=nullptr;
    std::vector<std::unique_ptr<Panel>> panels;
    Estimate estimate;
    std::size_t units=0,leaves=0;
  };
  struct Entry {SharedValues value;std::list<Point>::iterator age;};
  struct Candidate {
    Integral* integral=nullptr;
    std::size_t panel=0,cost=0;
    double score=-1;
  };
  struct Limit {};
  std::size_t width_,limit_,memory_limit_,cache_limit_,evaluations_=0,hits_=0;
  std::size_t refinements_=0;
  std::array<std::size_t,3> axis_refinements_{};
  int max_depth_;
  std::vector<Group> groups_;
  Evaluate evaluate_;
  Controller controller_;
  Observer observer_;
  std::map<Point,Entry> cache_;
  std::list<Point> age_;
  std::unique_ptr<Integral> root_;
  bool budget_blocked_=false,memory_blocked_=false,depth_blocked_=false;
  Estimate zero()const {return {Values(width_,0),Values(width_,0)};}

  std::vector<SharedValues> fetch(const std::vector<Point>& points) {
    std::vector<SharedValues> out(points.size());
    std::vector<Point> missing;
    std::vector<std::size_t> index;
    for(std::size_t i=0;i<points.size();++i) {
      auto found=cache_.find(points[i]);
      if(found!=cache_.end()) {
        out[i]=found->second.value;
        age_.splice(age_.end(),age_,found->second.age);++hits_;
      }else {missing.push_back(points[i]);index.push_back(i);}
    }
    if(missing.size()>limit_-evaluations_)throw Limit{};
    if(!missing.empty()) {
      evaluations_+=missing.size();
      auto values=evaluate_(missing);
      if(values.size()!=missing.size())throw std::runtime_error("IAI evaluator returned an invalid point count.");
      for(std::size_t j=0;j<missing.size();++j) {
        if(values[j].size()!=width_)throw std::runtime_error("IAI evaluator returned an invalid spectrum size.");
        for(double x:values[j])if(!std::isfinite(x))throw std::runtime_error("Non-finite IAI optical sample.");
        SharedValues value=std::make_shared<Values>(std::move(values[j]));
        out[index[j]]=value;
        if(cache_.size()>=cache_limit_) {cache_.erase(age_.front());age_.pop_front();}
        age_.push_back(missing[j]);
        const auto inserted=cache_.emplace(missing[j],Entry{std::move(value),std::prev(age_.end())});
        if(!inserted.second)age_.pop_back(); // Defensive duplicate in an evaluator batch.
      }
    }
    return out;
  }

  // Cache and tree share active spectra. Evicting an active cache entry cannot
  // remove a quadrature leaf; evicted orphan spectra are the only extra vectors.
  bool reserve(std::size_t extra) {
    const auto active=root_?root_->units:0;
    if(active>memory_limit_ || extra+scratch_units_>memory_limit_-active)return false;
    std::size_t orphan=0;
    for(const auto& item:cache_)if(item.second.value.use_count()==1)++orphan;
    const auto free=memory_limit_-active-extra-scratch_units_;
    while(orphan>free && !age_.empty()) {
      auto found=cache_.find(age_.front());
      if(found->second.value.use_count()==1)--orphan;
      cache_.erase(found);age_.pop_front();
    }
    return orphan<=free;
  }

  const Values& values(const Sample& s)const {
    return s.child?s.child->estimate.value:*s.leaf;
  }
  void update_panel(Panel& p) {
    const double half=0.5*(p.hi-p.lo),eps=std::numeric_limits<double>::epsilon();
    for(std::size_t j=0;j<width_;++j) {
      double high=0,low=0,absolute=0,inherited=0;
      for(int q=0;q<7;++q) {
        const double v=values(p.sample[q])[j];
        high+=kronrod_[q]*v;low+=gauss_[q]*v;absolute+=kronrod_[q]*std::abs(v);
        if(p.sample[q].child)
          inherited+=(kronrod_[q]+std::abs(kronrod_[q]-gauss_[q]))*p.sample[q].child->estimate.error[j];
      }
      double variation=0;
      for(int q=0;q<7;++q)
        variation+=kronrod_[q]*std::abs(values(p.sample[q])[j]-0.5*high);
      double error=std::abs(high-low);
      if(variation>0 && error>0)error=variation*std::pow(std::min(1.0,200*(error/variation)),1.5);
      p.local_error[j]=half*std::max(error,50*eps*absolute);
      p.estimate.value[j]=half*high;
      p.estimate.error[j]=p.local_error[j]+half*inherited;
      if(!std::isfinite(p.estimate.value[j]) || !std::isfinite(p.estimate.error[j]))
        throw std::runtime_error("IAI quadrature overflow.");
    }
  }

  void update_integral(Integral& n) {
    std::fill(n.estimate.value.begin(),n.estimate.value.end(),0);
    std::fill(n.estimate.error.begin(),n.estimate.error.end(),0);
    n.units=2;n.leaves=0;
    for(const auto& p:n.panels) {
      n.units+=3;
      for(const auto& sample:p->sample) {
        n.units+=sample.child?sample.child->units:1;
        n.leaves+=sample.child?sample.child->leaves:1;
      }
      for(std::size_t j=0;j<width_;++j) {
        n.estimate.value[j]+=p->estimate.value[j];n.estimate.error[j]+=p->estimate.error[j];
        if(!std::isfinite(n.estimate.value[j]) || !std::isfinite(n.estimate.error[j]))
          throw std::runtime_error("IAI accumulation overflow.");
      }
    }
  }

  std::unique_ptr<Panel> make_panel(Integral& n,double lo,double hi,int depth) {
    auto p=std::make_unique<Panel>();
    p->lo=lo;p->hi=hi;p->depth=depth;p->estimate=zero();p->local_error.assign(width_,0);
    const double mid=0.5*lo+0.5*hi,half=0.5*(hi-lo);
    if(n.axis==2) {
      std::vector<Point> points(7,n.prefix);
      for(int q=0;q<7;++q)points[q][n.axis]=mid+half*node_[q];
      auto sample=fetch(points);
      for(int q=0;q<7;++q)p->sample[q].leaf=std::move(sample[q]);
    }else {
      for(int q=0;q<7;++q) {
        auto point=n.prefix;point[n.axis]=mid+half*node_[q];
        p->sample[q].child=make_integral(n.axis+1,point,&n,p.get());
      }
    }
    update_panel(*p);
    return p;
  }
  std::unique_ptr<Integral> make_integral(int axis,Point prefix,Integral* parent,Panel* parent_panel) {
    auto n=std::make_unique<Integral>();
    n->axis=axis;n->prefix=prefix;n->parent=parent;n->parent_panel=parent_panel;n->estimate=zero();
    n->panels.push_back(make_panel(*n,-0.5,0.5,0));
    update_integral(*n);
    return n;
  }

  void validate_groups()const {
    bool controlled=false;
    for(const auto& g:groups_) {
      if(!g.count || g.first>width_ || g.count>width_-g.first ||
          !std::isfinite(g.tolerance) || g.tolerance<=0 || g.tolerance>=1 ||
          (!g.weights.empty() && g.weights.size()!=g.count))
        throw std::runtime_error("Invalid IAI spectrum group.");
      for(double w:g.weights)if(!std::isfinite(w) || w<=0)
        throw std::runtime_error("Invalid IAI spectrum norm weight.");
      controlled=controlled || g.control;
    }
    if(!controlled)throw std::runtime_error("IAI requires an active error-control group.");
  }
  double norm(const Values& v,const Group& g)const {
    double peak=0;
    for(std::size_t i=0;i<g.count;++i)
      peak=std::max(peak,std::abs(v[g.first+i])*(g.weights.empty()?1:g.weights[i]));
    return peak;
  }
  std::vector<double> relative_errors()const {
    std::vector<double> errors;
    for(const auto& g:groups_) {
      const double scale=norm(root_->estimate.value,g),error=norm(root_->estimate.error,g);
      errors.push_back(scale>0?error/scale:(error>0?std::numeric_limits<double>::infinity():0.0));
    }
    return errors;
  }
  std::vector<double> scales()const {
    std::vector<double> result;
    result.reserve(groups_.size());
    for(const auto& g:groups_) {
      result.push_back(norm(root_->estimate.value,g));
    }
    return result;
  }
  double ratio(const Values& error,double weight,const std::vector<double>& scale)const {
    double worst=0;
    for(std::size_t k=0;k<groups_.size();++k) {
      const auto& g=groups_[k];
      if(!g.control)continue;
      const double weighted=weight*norm(error,g);
      const double r=scale[k]>0 ? (weighted/scale[k])/g.tolerance :
          (weighted>0?std::numeric_limits<double>::infinity():0.0);
      worst=std::max(worst,r);
    }
    return worst;
  }

  void choose(Integral& n,double weight,const std::vector<double>& scale,Candidate& best) {
    // Completing a split requires two full replacement panels. Cost is an
    // upper bound on NEW terminal evaluations; accepted leaves need no replay.
    const std::size_t cost=n.axis==0?686:(n.axis==1?98:14);
    const std::size_t extra=n.axis==0?1252:(n.axis==1?174:20);
    for(std::size_t i=0;i<n.panels.size();++i) {
      auto& p=*n.panels[i];
      const double contribution=ratio(p.local_error,weight,scale);
      if(contribution>0) {
        if(p.depth>=max_depth_)depth_blocked_=true;
        else if(cost>limit_-evaluations_)budget_blocked_=true;
        else if(root_->units+extra+scratch_units_>memory_limit_)memory_blocked_=true;
        else {
          const double score=contribution/double(cost);
          if(score>best.score || (std::isinf(score) && std::isinf(best.score) && cost<best.cost))
            best={&n,i,cost,score};
        }
      }
      if(n.axis<2)for(int q=0;q<7;++q)
        choose(*p.sample[q].child,weight*0.5*(p.hi-p.lo)*
            (kronrod_[q]+std::abs(kronrod_[q]-gauss_[q])),scale,best);
    }
  }

  void refine(const Candidate& choice) {
    auto& n=*choice.integral;
    const auto lo=n.panels[choice.panel]->lo,hi=n.panels[choice.panel]->hi;
    const int depth=n.panels[choice.panel]->depth+1;
    const double mid=0.5*lo+0.5*hi;
    if(mid==lo || mid==hi)throw std::runtime_error("IAI interval reached floating-point resolution.");
    const std::size_t extra=n.axis==0?1252:(n.axis==1?174:20);
    if(!reserve(extra))throw std::runtime_error("IAI quadrature workspace accounting failed.");
    n.panels.reserve(n.panels.size()+1); // Commit below cannot allocate.
    auto left=make_panel(n,lo,mid,depth);
    auto right=make_panel(n,mid,hi,depth);
    // Commit atomically: a failed setup leaves the preceding 3D rule intact.
    n.panels[choice.panel]=std::move(left);n.panels.push_back(std::move(right));
    update_integral(n);
    auto* current=&n;
    while(current->parent) {
      update_panel(*current->parent_panel);
      current=current->parent;update_integral(*current);
    }
    ++refinements_;++axis_refinements_[n.axis];
    reserve(0); // Drop cached spectra made obsolete by outer-coordinate refinement.
  }
 public:
  AdaptiveK(std::size_t width,std::vector<Group> groups,std::size_t limit,int max_depth,
      std::size_t memory_entries,Evaluate evaluate,Controller controller={},Observer observer={})
      :width_(width),limit_(limit),memory_limit_(memory_entries),
       cache_limit_(std::max<std::size_t>(1,std::min(limit,memory_entries/2))),
       max_depth_(max_depth),groups_(std::move(groups)),evaluate_(std::move(evaluate)),
       controller_(std::move(controller)),observer_(std::move(observer)) {
    if(!width_ || limit_<343 || max_depth_<1)throw std::runtime_error("Invalid IAI work limits.");
    if(memory_limit_<initial_units_+scratch_units_)
      throw std::runtime_error("IAI workspace cannot hold the initial 343-point tree and its marginal estimates.");
    validate_groups();
  }
  AdaptiveK(const AdaptiveK&)=delete;
  AdaptiveK& operator=(const AdaptiveK&)=delete;
  std::size_t evaluations()const{return evaluations_;}
  Result run() {
    if(root_)throw std::runtime_error("An IAI integration object can be run only once.");
    Result result;
    root_=make_integral(0,Point{0,0,0},nullptr,nullptr);
    for(;;) {
      Snapshot state{root_->estimate.value,root_->estimate.error,evaluations_,root_->leaves,refinements_};
      const bool stable=controller_?controller_(state,groups_):true;
      validate_groups();
      const auto scale=scales();
      result.converged=stable && ratio(root_->estimate.error,1,scale)<=1;
      Candidate choice;
      if(!result.converged) {
        budget_blocked_=memory_blocked_=depth_blocked_=false;
        choose(*root_,1,scale,choice);
        if(!choice.integral)
          result.reason=budget_blocked_?"maximum k-point evaluations":
              (memory_blocked_?"quadrature workspace limit":
                  (depth_blocked_?"maximum interval depth":"quadrature roundoff/stability limit"));
      }
      state.finished=result.converged || !choice.integral;
      state.converged=result.converged;state.reason=result.reason;
      if(observer_ && !observer_(state) && !state.finished) {
        result.converged=false;result.reason="user requested stop";
        state.finished=true;state.reason=result.reason;
        observer_(state);
      }
      if(state.finished)break;
      try {refine(choice);}
      catch(const Limit&) {
        result.reason="maximum k-point evaluations";
        state.finished=true;state.reason=result.reason;
        if(observer_)observer_(state);
        break;
      }
    }
    result.active_k_points=root_->leaves;result.refinements=refinements_;
    result.axis_refinements=axis_refinements_;
    result.group_relative_errors=relative_errors();
    result.value=std::move(root_->estimate.value);result.error=std::move(root_->estimate.error);
    result.evaluations=evaluations_;result.cache_hits=hits_;
    return result;
  }
};
}
#endif
