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
 * \file KpmCacheStorage.h
 * \brief Indexed cache journals, checkpoints and record recovery.
 *
 * \note Internal to the kpm module; not part of the public tiberCAD API.
 */

#ifndef TC_KPM_CACHE_STORAGE_H
#define TC_KPM_CACHE_STORAGE_H

// Internal implementation, included by KpmMomentFile.h after shared types.
#include "KpmCacheCodec.h"
#include <chrono>
#include <filesystem>
#include <memory>
#include <new>

namespace kpm {
inline constexpr std::array<char,8> journal_magic{'T','C','K','P','M','C','A','C'};
inline constexpr std::uint64_t cache_record_tag=UINT64_C(0x524452434d504b54);
inline constexpr std::uint64_t cache_commit_tag=UINT64_C(0x52544d434d504b54);
inline constexpr std::uint64_t cache_index_tag=UINT64_C(0x525844494d504b54);
inline constexpr std::uint64_t cache_header_bytes=8+4+8+7*4+8;
inline constexpr std::uint64_t cache_frame_header_bytes=8+7*8+8+2*8+3*8+8+4+8+8;
inline constexpr std::uint64_t cache_frame_footer_bytes=16;

struct CacheEntry : MomentFileRecord {
  std::uint64_t bytes=0,checksum=0,payload=0;
  std::uint32_t codec=0;
};
template<class F> void cache_config_fields(MomentFileConfig& c,F f) {
  f(c.system);f(c.seed);f(c.lanczos_steps);f(c.colored_probes);
  f(c.orders);f(c.probes);f(c.backend);f(c.dimension);
}
template<class F> void cache_entry_fields(MomentKey& key,CacheEntry& e,F f) {
  f(key);f(e.hamiltonian);f(e.center);f(e.half_width);f(e.folded_k);
  f(e.bytes);f(e.codec);f(e.checksum);
}
inline std::uint64_t cache_entry_hash(MomentKey key,CacheEntry e) {
  Fingerprint hash;cache_entry_fields(key,e,[&](const auto& v){hash.add(v);});return hash.value();
}
inline std::uint64_t cache_header(std::istream& in,MomentFileConfig& c) {
  std::array<char,8> magic{};std::uint32_t order=0;std::uint64_t generation=0;
  read_cache_value(in,magic);read_cache_value(in,order);
  if(magic!=journal_magic || order!=moment_byte_order)
    throw std::runtime_error("unrecognized journal header or byte order");
  cache_config_fields(c,[&](auto& v){read_cache_value(in,v);});
  read_cache_value(in,generation);
  Fingerprint hash;hash.add(magic);hash.add(order);
  cache_config_fields(c,[&](const auto& v){hash.add(v);});hash.add(generation);
  return hash.value();
}
inline void cache_sync_file(const std::string& path) {
  int fd=::open(path.c_str(),O_RDONLY);
  if(fd<0)throw CacheIoError("open for synchronization",path,errno);
  int result;do {result=::fsync(fd);}while(result<0 && errno==EINTR);
  const int error=errno;::close(fd);
  if(result<0)throw CacheIoError("synchronize",path,error);
}
inline void cache_sync_directory(const std::string& path) {
  auto parent=std::filesystem::path(path).parent_path();
  cache_sync_file(parent.empty()?std::string("."):parent.string());
}
inline bool valid_cache_entry(const CacheEntry& e,int orders) {
  const auto raw=std::uint64_t(orders)*sizeof(double);
  return orders>=2 && e.has_coordinates() && std::isfinite(e.center) && std::isfinite(e.half_width) && e.half_width>0 &&
      std::all_of(e.folded_k.begin(),e.folded_k.end(),[&](double v){
        return e.has_coordinates()?std::isfinite(v):std::isnan(v);
      }) && ((e.codec==0 && e.bytes==raw) || (e.codec==1 && sizeof(double)==8 && e.bytes>0 && e.bytes<raw));
}
inline void write_cache_index(const std::string& path,std::uint64_t stamp,std::uint64_t end,
    const std::map<MomentKey,CacheEntry>& entries) {
  TemporaryMomentFile temp(path+".idx");
  std::ofstream out(temp.path(),std::ios::binary);
  if(!out)throw CacheIoError("open index for",path,errno);
  Fingerprint hash;
  const auto put=[&](const auto& v){write_cache_value(out,v);hash.add(v);};
  put(cache_index_tag);put(stamp);put(end);put(std::uint64_t(entries.size()));
  for(const auto& item:entries) {
    auto key=item.first;auto e=item.second;
    cache_entry_fields(key,e,put);put(e.payload);
  }
  write_cache_value(out,hash.value());out.close();
  if(!out)throw CacheIoError("write index for",path,errno);
  cache_sync_file(temp.path());
  temp.install(path+".idx");cache_sync_directory(path);
}

class MomentFileReader {
  friend class MomentFileWriter;
 public:
  void open(const std::string& path,const MomentFileConfig& expected,bool indexed_file=true) {
    close();_path=path;
    _in.open(path,std::ios::binary);
    if(!_in)throw std::runtime_error("cannot open the file");
    MomentFileConfig actual{};_stamp=cache_header(_in,actual);_orders=actual.orders;_dimension=actual.dimension;
    if(actual.system!=expected.system)throw std::runtime_error("Hamiltonian provider or atomic structure changed");
    if(actual.seed!=expected.seed || actual.lanczos_steps!=expected.lanczos_steps ||
        actual.colored_probes!=expected.colored_probes || actual.orders!=expected.orders ||
        actual.probes!=expected.probes || actual.backend!=expected.backend)
      throw std::runtime_error("cache seed, bounds, probe mode, moments, probes or backend changed");
    if(actual.orders<2 || actual.dimension<1 ||
        (expected.dimension>0 && actual.dimension!=expected.dimension))
      throw std::runtime_error("invalid or incompatible cached dimension");
    _in.seekg(0,std::ios::end);
    const auto size=static_cast<std::streamoff>(_in.tellg());
    if(size<0)throw std::runtime_error("cannot determine journal size");
    const auto end=std::uint64_t(size);
    _valid_end=cache_header_bytes;
    const bool indexed=indexed_file && load_index(end);
    const auto indexed_end=_valid_end;
    _in.clear();_in.seekg(static_cast<std::streamoff>(_valid_end));
    while(end-_valid_end>=cache_frame_header_bytes+cache_frame_footer_bytes) {
      std::uint64_t tag=0,header_hash=0;
      MomentKey key{};CacheEntry e;e.dimension=_dimension;
      read_cache_value(_in,tag);
      cache_entry_fields(key,e,[&](auto& v){read_cache_value(_in,v);});
      read_cache_value(_in,header_hash);
      if(tag!=cache_record_tag || header_hash!=cache_entry_hash(key,e) || !valid_cache_entry(e,_orders))
        throw std::runtime_error("invalid journal record header");
      e.payload=_valid_end+cache_frame_header_bytes;
      if(e.bytes>end-e.payload-cache_frame_footer_bytes)break; // Incomplete last record.
      _in.seekg(static_cast<std::streamoff>(e.payload+e.bytes));
      std::uint64_t commit=0,check=0;read_cache_value(_in,commit);read_cache_value(_in,check);
      if(commit!=cache_commit_tag || check!=header_hash)
        throw std::runtime_error("invalid journal record commit");
      // Per-k journals publish replacements only after the commit footer.
      if (actual.probes<0) _index.insert_or_assign(key,e);
      else if(!_index.emplace(key,e).second)throw std::runtime_error("duplicate journal record");
      _valid_end=e.payload+e.bytes+cache_frame_footer_bytes;
    }
    _in.clear();
    if(indexed_file && (!indexed || indexed_end!=_valid_end)) {
      // The sidecar is optional, including on read-only cache mounts.
      try {write_cache_index(path,_stamp,_valid_end,_index);}
      catch(const CacheIoError&) {}
    }
  }
  const MomentFileRecord* find(const MomentKey& key) const {
    const auto i=_index.find(key);return i==_index.end()?nullptr:&i->second;
  }
  std::size_t size()const{return _index.size();}
  template<class Operation> void for_each_record(const Operation& operation)const {
    for(const auto& e:_index)operation(e.first,static_cast<const MomentFileRecord&>(e.second));
  }
  void read(const MomentKey& key,std::vector<double>& moments) {
    const auto& e=_index.at(key);
    moments.resize(_orders);_in.clear();_in.seekg(static_cast<std::streamoff>(e.payload));
    if(e.codec==0) {
      if(!_in.read(reinterpret_cast<char*>(moments.data()),static_cast<std::streamsize>(e.bytes)))
        throw std::runtime_error("truncated journal payload");
    }else {
      std::vector<unsigned char> packed(static_cast<std::size_t>(e.bytes));
      if(!_in.read(reinterpret_cast<char*>(packed.data()),static_cast<std::streamsize>(packed.size())) ||
          !unpack_cache_planes(packed,moments))throw std::runtime_error("invalid compressed cache payload");
    }
    Fingerprint check;check.append(moments.data(),moments.size()*sizeof(double));
    if(check.value()!=e.checksum)throw std::runtime_error("moment checksum mismatch");
    if(!std::all_of(moments.begin(),moments.end(),[](double v){return std::isfinite(v);}))
      throw std::runtime_error("non-finite cached moment");
  }
  void close() {
    _in.close();_in.clear();_index.clear();
    _valid_end=_stamp=0;_orders=_dimension=0;_path.clear();
  }
 private:
  bool load_index(std::uint64_t file_end) {
    try {
      std::ifstream in(_path+".idx",std::ios::binary);
      if(!in)return false;
      Fingerprint hash;
      const auto get=[&](auto& v){read_cache_value(in,v);hash.add(v);};
      std::uint64_t tag=0,stamp=0,end=0,count=0;
      get(tag);get(stamp);get(end);get(count);
      if(tag!=cache_index_tag || stamp!=_stamp || end<cache_header_bytes || end>file_end ||
          count>(end-cache_header_bytes)/(cache_frame_header_bytes+cache_frame_footer_bytes))
        throw std::runtime_error("stale cache index");
      for(std::uint64_t i=0;i<count;++i) {
        MomentKey key{};CacheEntry e;e.dimension=_dimension;
        cache_entry_fields(key,e,get);get(e.payload);
        if(!valid_cache_entry(e,_orders) || e.payload<cache_header_bytes+cache_frame_header_bytes ||
            e.payload>end || e.bytes>end-e.payload || end-e.payload-e.bytes<cache_frame_footer_bytes ||
            !_index.emplace(key,e).second)throw std::runtime_error("invalid cache index entry");
      }
      std::uint64_t check=0;read_cache_value(in,check);
      if(check!=hash.value() || in.peek()!=std::char_traits<char>::eof())
        throw std::runtime_error("invalid cache index checksum");
      _valid_end=end;return true;
    }catch(const std::runtime_error&) {_index.clear();return false;}
  }
  std::ifstream _in;
  std::map<MomentKey,CacheEntry> _index;
  std::string _path;
  int _orders=0,_dimension=0;
  std::uint64_t _stamp=0,_valid_end=0;
};

class MomentFileWriter {
 public:
  static std::uint64_t bytes_for_records(const MomentFileConfig& c,std::uint64_t count) {
    if(c.orders<2)throw std::runtime_error("invalid cache moment count");
    // Raw payload upper bound, plus frames and two index snapshots.
    const auto record=std::uint64_t(c.orders)*sizeof(double)+cache_frame_header_bytes+
        cache_frame_footer_bytes+2*(cache_frame_header_bytes+8);
    if(count>(std::numeric_limits<std::uint64_t>::max()-cache_header_bytes-128)/record)
      throw std::runtime_error("cache size exceeds integer range");
    return cache_header_bytes+128+count*record;
  }
  MomentFileWriter(const std::string& path,const MomentFileConfig& config,const MomentFileReader* previous=nullptr,bool indexed_file=true)
      :_path(path),_config(config),_indexed_file(indexed_file) {
    if(config.orders<2 || config.dimension<1)throw std::runtime_error("invalid cache configuration");
    if(previous) {
      std::ifstream check(path,std::ios::binary);MomentFileConfig actual{};
      if(!check || cache_header(check,actual)!=previous->_stamp ||
          actual.dimension!=config.dimension || actual.orders!=config.orders ||
          actual.system!=config.system || actual.seed!=config.seed ||
          actual.lanczos_steps!=config.lanczos_steps || actual.colored_probes!=config.colored_probes ||
          actual.probes!=config.probes || actual.backend!=config.backend)
        throw std::runtime_error("append cache changed since validation");
      _index=previous->_index;_stamp=previous->_stamp;_end=previous->_valid_end;
      _out.open(path,std::ios::binary|std::ios::in|std::ios::out);
      if(!_out)throw CacheIoError("open journal for append",path,errno);
      // Discard only an incomplete trailing record left by an interrupted write.
      if(::truncate(path.c_str(),static_cast<off_t>(_end))!=0)
        throw CacheIoError("trim incomplete journal tail",path,errno);
      _out.seekp(static_cast<std::streamoff>(_end));
      _published=true;_indexed_count=_index.size();
    }else {
      _working=std::make_unique<TemporaryMomentFile>(path);
      _out.open(_working->path(),std::ios::binary|std::ios::out|std::ios::trunc);
      if(!_out)throw CacheIoError("open new journal for",path,errno);
      Fingerprint generation;generation.append(_working->path().data(),_working->path().size());
      generation.add(std::chrono::steady_clock::now().time_since_epoch().count());
      generation.add(::getpid());
      const auto id=generation.value();
      write_cache_value(_out,journal_magic);write_cache_value(_out,moment_byte_order);
      auto c=config;cache_config_fields(c,[&](const auto& v){write_cache_value(_out,v);});
      write_cache_value(_out,id);_out.flush();
      if(!_out)throw CacheIoError("write journal header for",path,errno);
      std::ifstream check(_working->path(),std::ios::binary);
      _stamp=cache_header(check,c);_end=cache_header_bytes;
    }
    if(!_out)throw CacheIoError("initialize journal for",path,errno);
    _last_sync=std::chrono::steady_clock::now();_synced_end=_end;
  }
  std::string statistics()const {
    return "new records="+std::to_string(_new_records)+
        "; raw payload bytes="+std::to_string(_raw_bytes)+
        "; stored payload bytes="+std::to_string(_stored_bytes)+
        "; losslessly compressed records="+std::to_string(_compressed_records);
  }
  void append(const MomentKey& key,const MomentFileRecord& record,const std::vector<double>& moments) {
    if(moments.size()!=static_cast<std::size_t>(_config.orders) || record.dimension!=_config.dimension)
      throw std::runtime_error("invalid cache record shape");
    if(_config.probes>=0 && _index.find(key)!=_index.end())return;
    CacheEntry e;static_cast<MomentFileRecord&>(e)=record;
    const auto raw=std::uint64_t(moments.size())*sizeof(double);
    if(raw>std::numeric_limits<std::size_t>::max())throw std::runtime_error("cache payload exceeds address range");
    std::vector<unsigned char> packed;
    // Bound optional codec memory independently of the numeric workspace.
    if(raw<=64u*1024u*1024u)try {packed=compress_cache(moments);}
    catch(const std::bad_alloc&) {}
    e.codec=packed.empty()?0:1;e.bytes=packed.empty()?raw:packed.size();
    if(!valid_cache_entry(e,_config.orders))throw std::runtime_error("invalid cache record metadata");
    if(_end>std::uint64_t(std::numeric_limits<std::streamoff>::max())-
        cache_frame_header_bytes-cache_frame_footer_bytes ||
        e.bytes>std::uint64_t(std::numeric_limits<std::streamoff>::max())-_end-
        cache_frame_header_bytes-cache_frame_footer_bytes)throw std::runtime_error("cache exceeds stream range");
    Fingerprint check;check.append(moments.data(),static_cast<std::size_t>(raw));e.checksum=check.value();
    auto copy=key;const auto header_hash=cache_entry_hash(copy,e);
    write_cache_value(_out,cache_record_tag);
    cache_entry_fields(copy,e,[&](const auto& v){write_cache_value(_out,v);});
    write_cache_value(_out,header_hash);
    e.payload=_end+cache_frame_header_bytes;
    _out.write(packed.empty()?reinterpret_cast<const char*>(moments.data()):
        reinterpret_cast<const char*>(packed.data()),static_cast<std::streamsize>(e.bytes));
    write_cache_value(_out,cache_commit_tag);write_cache_value(_out,header_hash);
    if(!_out)throw CacheIoError("append record to",_path,errno);
    _end=e.payload+e.bytes+cache_frame_footer_bytes;_index.insert_or_assign(key,e);
    ++_new_records;_raw_bytes+=raw;_stored_bytes+=e.bytes;
    if(e.codec)++_compressed_records;
    const auto now=std::chrono::steady_clock::now();
    if(!_published || _end-_synced_end>=64u*1024u*1024u ||
        now-_last_sync>=std::chrono::seconds(5))checkpoint(false);
  }
  bool synced() const { return _synced_end==_end; }
  void checkpoint(bool last) {
    _out.flush();
    if(!_out)throw CacheIoError("flush journal for",_path,errno);
    cache_sync_file(_published?_path:_working->path());
    if(!_published) {
      _working->install(_path);_working.reset();_published=true;cache_sync_directory(_path);
    }
    _synced_end=_end;_last_sync=std::chrono::steady_clock::now();
    // Bound cumulative index traffic; data checkpoints never copy old payloads.
    if(_indexed_file && (last || _indexed_count==0 || _index.size()>=2*_indexed_count ||
        _index.size()-_indexed_count>=4096)) {
      // Failure to publish an optional index does not invalidate committed data.
      try {write_cache_index(_path,_stamp,_end,_index);_indexed_count=_index.size();}
      catch(const CacheIoError&) {_indexed_count=_index.size();}
    }
    if(last) {_out.close();if(!_out)throw CacheIoError("close journal for",_path,errno);}
  }
 private:
  std::string _path;
  MomentFileConfig _config;
  std::unique_ptr<TemporaryMomentFile> _working;
  std::fstream _out;
  std::map<MomentKey,CacheEntry> _index;
  bool _indexed_file=true, _published=false;
  std::uint64_t _stamp=0,_end=0,_synced_end=0;
  std::size_t _indexed_count=0;
  std::uint64_t _new_records=0,_raw_bytes=0,_stored_bytes=0,_compressed_records=0;
  std::chrono::steady_clock::time_point _last_sync;
};
}
#endif
