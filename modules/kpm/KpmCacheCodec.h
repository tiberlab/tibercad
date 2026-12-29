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
 * \file KpmCacheCodec.h
 * \brief Lossless encoding of cached KPM records.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_CACHE_CODEC_H
#define TC_KPM_CACHE_CODEC_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace kpm {
// Codec 1: byte planes of binary64 values, XOR prediction within each plane,
// then zero-run/literal packets. No floating-point conversion or dependency.
// The native representation is protected by the container's byte-order marker.
inline std::vector<unsigned char> pack_cache_planes(const double* values,std::size_t count) {
  const auto* raw=reinterpret_cast<const unsigned char*>(values);
  std::vector<unsigned char> packed;
  packed.reserve(count*sizeof(double)/2);
  const auto limit=count*sizeof(double)*7/8;
  for(std::size_t plane=0;plane<sizeof(double);++plane) {
    const auto delta=[&](std::size_t i) {
      return static_cast<unsigned char>(raw[i*sizeof(double)+plane]^
          (i?raw[(i-1)*sizeof(double)+plane]:0));
    };
    for(std::size_t i=0;i<count;) {
      std::size_t zeros=0;
      while(i+zeros<count && zeros<128 && delta(i+zeros)==0)++zeros;
      if(zeros>=2) {
        packed.push_back(static_cast<unsigned char>(128+zeros-1));i+=zeros;
      }else {
        const auto first=i++;
        while(i<count && i-first<128) {
          if(delta(i)==0 && i+1<count && delta(i+1)==0)break;
          ++i;
        }
        packed.push_back(static_cast<unsigned char>(i-first-1));
        for(auto j=first;j<i;++j)packed.push_back(delta(j));
      }
      if(packed.size()>=limit)return {};
    }
  }
  return packed;
}
inline std::vector<unsigned char> compress_cache(const std::vector<double>& values) {
  // Tiny records stay raw. Small photon vectors need only one bounded trial;
  // large records first sample the beginning, middle and end. Zero-filled
  // photon tails can compress well without paying for a larger pilot.
  if(sizeof(double)!=8 || values.size()<256)return {};
  if(values.size()<=1024)return pack_cache_planes(values.data(),values.size());
  std::vector<double> sample;
  sample.reserve(768);
  for(auto start:{std::size_t(0),(values.size()-256)/2,values.size()-256})
    sample.insert(sample.end(),values.begin()+start,values.begin()+start+256);
  if(pack_cache_planes(sample.data(),sample.size()).empty())return {};
  return pack_cache_planes(values.data(),values.size());
}
inline bool unpack_cache_planes(const std::vector<unsigned char>& packed,std::vector<double>& values) {
  auto* raw=reinterpret_cast<unsigned char*>(values.data());
  std::size_t cursor=0;
  for(std::size_t plane=0;plane<sizeof(double);++plane) {
    unsigned char previous=0;
    for(std::size_t i=0;i<values.size();) {
      if(cursor==packed.size())return false;
      const auto tag=packed[cursor++];
      const auto count=std::size_t(tag&127)+1;
      if(count>values.size()-i || (tag<128 && count>packed.size()-cursor))return false;
      for(std::size_t j=0;j<count;++j) {
        if(tag<128)previous^=packed[cursor++];
        raw[(i++)*sizeof(double)+plane]=previous;
      }
    }
  }
  return cursor==packed.size();
}
}
#endif
