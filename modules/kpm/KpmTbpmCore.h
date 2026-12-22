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
 * \file KpmTbpmCore.h
 * \brief Shared CPU/CUDA time-propagation operations.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_TBPM_CORE_H
#define TC_KPM_TBPM_CORE_H
#include "KpmTbpmData.h"
namespace kpm { namespace tbpm_detail {
// One implementation of operator ordering for CPU and multi-block CUDA.
// All calls are collective inside the CPU row-parallel OpenMP team.
template<class Ops>
void filter(Ops& ops,std::size_t count,const typename Ops::Value* source,
    typename Ops::Value* output,const double* coefficients,int orders,typename Ops::Value* scratch) {
  auto *b1=scratch,*b2=scratch+count,*b0=scratch+2*count;
  ops.zero(2*count,b1);
  for(int m=orders-1;m>=1;--m) {
    ops.recur(false,count,b1,b2,b0,2,-1,source,coefficients[m]);
    auto* spare=b2;b2=b1;b1=b0;b0=spare;
  }
  ops.recur(false,count,b1,b2,output,1,-1,source,coefficients[0]);
}
template<class Ops>
void initialize(Ops& ops,int n,int batch,const OpticalBatchRecord& record,const TbpmData& d,
    const typename Ops::Value* seeds,typename Ops::Value* states,typename Ops::Value* scratch,
    double* mass) {
  const auto count=std::size_t(n)*batch;
  auto *temp=scratch+3*count,*other=scratch+4*count;
  filter(ops,count,seeds,temp,d.initial_window,d.window_orders,scratch);
  filter(ops,count,temp,states,record.initial,record.ni,scratch);
  ops.recur(true,count,states,nullptr,states+count,1,0,nullptr,0);
  filter(ops,count,states+count,temp,d.final_window,d.window_orders,scratch);
  filter(ops,count,temp,other,record.final,record.nf,scratch);
  ops.mass(n,batch,other,mass);
  // Squared final amplitudes, including occupation, occur exactly once
  // in the trace. The initial amplitude is on each side of the random probe.
  filter(ops,count,other,temp,record.final,record.nf,scratch);
  filter(ops,count,temp,states+count,d.final_window,d.window_orders,scratch);
  ops.copy(2*count,states,states+2*count);
}
template<class Ops>
void step(Ops& ops,std::size_t count,const TbpmData& d,typename Ops::Value* states,
    typename Ops::Value* work) {
  auto *previous=work,*current=work+4*count,*next=work+8*count,*sum=work+12*count;
  ops.copy(4*count,states,previous);
  ops.recur(false,4*count,states,nullptr,current,1,0,nullptr,0);
  ops.combine(4*count,count,previous,sum,d.propagation[0],true);
  ops.combine(4*count,count,current,sum,d.propagation[1],false);
  for(int m=2;m<d.orders;++m) {
    ops.recur(false,4*count,current,previous,next,2,-1,nullptr,0);
    ops.combine(4*count,count,next,sum,d.propagation[m],false);
    auto* spare=previous;previous=current;current=next;next=spare;
  }
  ops.copy(4*count,sum,states);
}
}}
#endif
