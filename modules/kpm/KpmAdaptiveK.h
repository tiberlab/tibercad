/* This file is part of TiberCAD and is licensed under GPL-3.0-or-later. */
#ifndef TC_KPM_ADAPTIVE_K_H
#define TC_KPM_ADAPTIVE_K_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <iterator>
#include <list>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace kpm {
// Vector-valued, nested 1D adaptive integration over a primitive reciprocal cell.
// Adaptation of Van Munoz et al., PRB 111, 195162 (2025), Sec. III C / App. A.
// The optical evaluator supplies both the requested spectra and broader auxiliary
// spectra. Error estimates are quadrature diagnostics, not stochastic error bounds.
class AdaptiveK {
 public:
  using Point=std::array<double,3>;
  using Values=std::vector<double>;
  using Evaluate=std::function<std::vector<Values>(const std::vector<Point>&)>;
  struct Group {std::size_t first,count;double tolerance;};
  struct Result {
    Values value,error;
    std::size_t evaluations=0,cache_hits=0;
    bool converged=false;
    std::string reason;
  };
  struct BoundsChanged : std::runtime_error {
    BoundsChanged():std::runtime_error("IAI spectral interval expansion required."){}
  };
 private:
  // Embedded Gauss(3)/Kronrod(7), degree 5/11. The small pair limits the
  // expensive initial tensor rule to 343 k points, rather than 3375 for G7/K15.
  inline static constexpr std::array<double,7> node_{
      -0.9604912687080202834,-0.7745966692414833770,-0.4342437493468025580,
       0.0,0.4342437493468025580,0.7745966692414833770,0.9604912687080202834};
  inline static constexpr std::array<double,7> kronrod_{
      0.1046562260264672652,0.2684880898683334407,0.4013974147759622229,
      0.4509165386584741423,0.4013974147759622229,0.2684880898683334407,0.1046562260264672652};
  inline static constexpr std::array<double,7> gauss_{
      0.0,5.0/9,0.0,8.0/9,0.0,5.0/9,0.0};
  struct Estimate {Values value,error;};
  struct Panel {double lo,hi;int depth;Estimate estimate;};
  struct Limit {};
  struct Entry {Values value;std::list<Point>::iterator age;};
  std::size_t width_,limit_,cache_limit_,evaluations_=0,hits_=0;
  int max_depth_;
  std::vector<Group> groups_;
  Evaluate evaluate_;
  std::map<Point,Entry> cache_;
  std::list<Point> age_;
  Estimate best_;
  bool depth_limited_=false;
  Estimate zero()const {return {Values(width_,0),Values(width_,0)};}

  std::vector<Values> fetch(const std::vector<Point>& points) {
    std::vector<Values> out(points.size());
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
      // Count attempted evaluations too: a resource/bounds fallback must not
      // turn the configured work limit into an unbounded retry loop.
      evaluations_+=missing.size();
      auto values=evaluate_(missing);
      if(values.size()!=missing.size())throw std::runtime_error("IAI evaluator returned an invalid point count.");
      for(std::size_t j=0;j<missing.size();++j) {
        if(values[j].size()!=width_)throw std::runtime_error("IAI evaluator returned an invalid spectrum size.");
        for(double x:values[j])if(!std::isfinite(x))throw std::runtime_error("Non-finite IAI optical sample.");
        out[index[j]]=std::move(values[j]);
        if(cache_.size()>=cache_limit_) {cache_.erase(age_.front());age_.pop_front();}
        age_.push_back(missing[j]);
        cache_.emplace(missing[j],Entry{out[index[j]],std::prev(age_.end())});
      }
    }
    return out;
  }

  double ratio(const Estimate& e,double tolerance_factor=1,const Values* scale=nullptr)const {
    const auto& reference=scale?*scale:e.value;
    double worst=0;
    for(const auto& group:groups_) {
      double magnitude=0,error=0;
      for(std::size_t j=group.first;j<group.first+group.count;++j) {
        magnitude=std::max(magnitude,std::abs(reference[j]));
        error=std::max(error,e.error[j]);
      }
      const double tolerance=group.tolerance*tolerance_factor;
      const double r=magnitude>0 ? (error/magnitude)/tolerance :
          (error>0?std::numeric_limits<double>::infinity():0.0);
      worst=std::max(worst,r);
    }
    return worst;
  }

  Panel panel(int axis,Point point,double lo,double hi,int depth) {
    const double mid=0.5*lo+0.5*hi,half=0.5*(hi-lo);
    std::array<Estimate,7> sample;
    if(axis==2) {
      std::vector<Point> points(7,point);
      for(int q=0;q<7;++q)points[q][axis]=mid+half*node_[q];
      auto values=fetch(points);
      for(int q=0;q<7;++q)sample[q]={std::move(values[q]),Values(width_,0)};
    }else {
      for(int q=0;q<7;++q) {
        point[axis]=mid+half*node_[q];
        sample[q]=integrate(axis+1,point);
      }
    }
    auto estimate=zero();
    const double eps=std::numeric_limits<double>::epsilon();
    for(std::size_t j=0;j<width_;++j) {
      double high=0,low=0,absolute=0,inherited=0;
      for(int q=0;q<7;++q) {
        high+=kronrod_[q]*sample[q].value[j];
        low+=gauss_[q]*sample[q].value[j];
        absolute+=kronrod_[q]*std::abs(sample[q].value[j]);
        // Include uncertainty in both embedded rules, not just the
        // returned Kronrod marginal.
        inherited+=(kronrod_[q]+std::abs(kronrod_[q]-gauss_[q]))*sample[q].error[j];
      }
      double variation=0;
      for(int q=0;q<7;++q)
        variation+=kronrod_[q]*std::abs(sample[q].value[j]-0.5*high);
      double error=std::abs(high-low);
      // QUADPACK-style variation scaling and a floating-point floor.
      if(variation>0 && error>0)error=variation*std::pow(std::min(1.0,200*(error/variation)),1.5);
      estimate.value[j]=half*high;
      estimate.error[j]=half*(std::max(error,50*eps*absolute)+inherited);
      if(!std::isfinite(estimate.value[j]) || !std::isfinite(estimate.error[j]))
        throw std::runtime_error("IAI quadrature overflow.");
    }
    return {lo,hi,depth,std::move(estimate)};
  }

  Estimate integrate(int axis,Point point) {
    std::vector<Panel> panels;
    panels.push_back(panel(axis,point,-0.5,0.5,0));
    auto total=panels.front().estimate;
    // Keep inner errors below the outer budget; explicitly propagate them
    // through every outer Kronrod rule instead of treating marginals as exact.
    const double factor=axis==0?1.0:0.125;
    for(;;) {
      if(axis==0)best_=total;
      if(ratio(total,factor)<=1)return total;
      std::size_t selected=panels.size();
      double score=-1;
      for(std::size_t i=0;i<panels.size();++i) {
        if(panels[i].depth>=max_depth_)continue;
        // Scale local errors by the CURRENT global spectrum of this 1D
        // integral. A tiny local contribution must not demand relative digits.
        const double candidate=ratio(panels[i].estimate,factor,&total.value);
        if(candidate>score){score=candidate;selected=i;}
      }
      if(selected==panels.size()) {depth_limited_=true;return total;}
      const auto lo=panels[selected].lo,hi=panels[selected].hi;
      const int depth=panels[selected].depth+1;
      const double mid=0.5*lo+0.5*hi;
      if(mid==lo || mid==hi){depth_limited_=true;return total;}
      // Preserve a complete covering rule if the budget is exhausted while
      // either child (or one of its nested integrals) is being evaluated.
      auto left=panel(axis,point,lo,mid,depth);
      auto right=panel(axis,point,mid,hi,depth);
      panels[selected]=std::move(left);panels.push_back(std::move(right));
      total=zero();
      for(const auto& p:panels)for(std::size_t j=0;j<width_;++j) {
        total.value[j]+=p.estimate.value[j];total.error[j]+=p.estimate.error[j];
        if(!std::isfinite(total.value[j]) || !std::isfinite(total.error[j]))
          throw std::runtime_error("IAI accumulation overflow.");
      }
    }
  }

  void initial_rule() {
    // Pre-evaluate a complete tensor rule before refining any nested slice.
    // This provides a valid, explicitly UNCONVERGED fallback on work exhaustion.
    best_=zero();
    std::array<Values,3> low{Values(width_,0),Values(width_,0),Values(width_,0)};
    for(int x=0;x<7;++x)for(int y=0;y<7;++y) {
      std::vector<Point> points(7);
      for(int z=0;z<7;++z)points[z]={0.5*node_[x],0.5*node_[y],0.5*node_[z]};
      const auto values=fetch(points);
      for(int z=0;z<7;++z)for(std::size_t j=0;j<width_;++j) {
        const double v=0.125*values[z][j];
        best_.value[j]+=kronrod_[x]*kronrod_[y]*kronrod_[z]*v;
        low[0][j]+=gauss_[x]*kronrod_[y]*kronrod_[z]*v;
        low[1][j]+=kronrod_[x]*gauss_[y]*kronrod_[z]*v;
        low[2][j]+=kronrod_[x]*kronrod_[y]*gauss_[z]*v;
      }
    }
    for(std::size_t j=0;j<width_;++j)for(int axis=0;axis<3;++axis)
      best_.error[j]+=std::abs(best_.value[j]-low[axis][j]);
  }
 public:
  AdaptiveK(std::size_t width,std::vector<Group> groups,std::size_t limit,int max_depth,
      std::size_t cache_entries,Evaluate evaluate)
      :width_(width),limit_(limit),cache_limit_(std::max<std::size_t>(343,cache_entries)),
       max_depth_(max_depth),groups_(std::move(groups)),evaluate_(std::move(evaluate)) {
    if(!width_ || limit_<343 || max_depth_<1)throw std::runtime_error("Invalid IAI work limits.");
    for(const auto& g:groups_)if(!g.count || g.first>width_ || g.count>width_-g.first ||
        !std::isfinite(g.tolerance) || g.tolerance<=0 || g.tolerance>=1)
      throw std::runtime_error("Invalid IAI spectrum group.");
  }
  AdaptiveK(const AdaptiveK&)=delete;
  AdaptiveK& operator=(const AdaptiveK&)=delete;
  std::size_t evaluations()const{return evaluations_;}
  Result run() {
    Result result;
    initial_rule();
    try {
      best_=integrate(0,Point{0,0,0});
      result.converged=ratio(best_)<=1;
      if(!result.converged)result.reason=depth_limited_?"maximum interval depth":"unresolved nested quadrature";
    }catch(const Limit&) {result.reason="maximum k-point evaluations";}
    result.value=std::move(best_.value);result.error=std::move(best_.error);
    result.evaluations=evaluations_;result.cache_hits=hits_;
    return result;
  }
};
}
#endif
