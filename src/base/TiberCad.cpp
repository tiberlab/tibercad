/*
 * This file is part of tiberCAD.
 *
 * tiberCAD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * tiberCAD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
 */

/*!
 * \file TiberCad.C
 * \brief tiberCAD API implementation.
 */


#include "tibercad/base/tiber_config.h"
#include "tibercad/base/TiberCad.h"
#include "control/Control.h"
#include "tibercad/solver/slepc/EigenSolver.h"
#include "tibercad/io/Database.h"
#include "tibercad/utils/Utils.h"
#include "tibercad/utils/CudaRuntime.h"
#include "tibercad/io/Messages.h"
#include "tibercad/base/InitFailedException.h"

#include "io/DLLoader.h"

#include "libmesh/libmesh.h"
#include "petscsys.h"
#include "petscerror.h"

#include <cerrno>
#include <cctype>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <exception>

//#ifdef _WIN32
 #include "omp.h"
//#endif


#ifndef ARCH
#error "Architecture has to be specified on the command line as string"
#endif

// we hand an empty command line to underlying libraries
namespace
{
  int __empty_argc = 2;
  char** __empty_argv = new char*[2];
  char __executable[] = "tibercad";
  char __option[] = "--node-major-dofs";
}


std::list<std::string>
TiberCad::_filename_suffix;


Control*
TiberCad::_control = NULL;


unsigned int
TiberCad::_object_counter = 0;

bool
TiberCad::_is_initialized = false;

std::string
TiberCad::_tiberroot = "";


const std::string
TiberCad::_git_revision = TC_REVISION;

const std::string
TiberCad::_git_hash = TC_HASH;

const std::string
TiberCad::_git_modified = TC_MODIFIED;

const std::string
TiberCad::_compilation_date = TC_COMPDATE;

const std::string
TiberCad::_compilation_system = TC_COMPSYS;


libMesh::Parallel::Communicator
TiberCad::_mpi_comm;


TiberCad::TiberCad(MPI_Comm mpi_comm) :
  _libmeshinit(NULL)
{
  if (_object_counter > 0)
    throw InitFailedException("Only one TiberCAD instance may exist in a process!");

  _object_counter++;

  _mpi_comm.duplicate(mpi_comm);
}


TiberCad::~TiberCad(void)
{
  cleanup();
}



libMesh::Parallel::Communicator&
TiberCad::get_mpi_comm()
{
  return(_mpi_comm);
}


std::string
TiberCad::version_string(bool include_compilation_date)
{
  std::ostringstream os;
  os << _git_revision;
  if (include_compilation_date)
    os << " compiled on " << _compilation_date;

  return os.str();
}

const std::string&
TiberCad::compilation_date(void)
{
  return _compilation_date;
}


const std::string&
TiberCad::compilation_system(void)
{
  return _compilation_system;
}


const std::string&
TiberCad::last_modification(void)
{
  return _git_modified;
}



std::string
TiberCad::arch_string(void)
{
  return std::string(ARCH);
}



const std::string&
TiberCad::software_revision(void)
{
  return _git_revision;
}



const std::string&
TiberCad::git_hash(void)
{
  return _git_hash;
}



void
TiberCad::prepare_parallel_environment(void)
{
  // CUDA-aware MPI can initialize CUDA inside MPI_Init; set GPU ordering first.
  try
  {
    CudaRuntime::prepare_environment();
  }
  catch (const std::exception& error)
  {
    std::cerr << "TiberCAD: " << error.what() << std::endl;
    std::exit(EXIT_FAILURE);
  }
#ifndef _WIN32
  const auto configured = [](const char* name)
  {
    const char* value = std::getenv(name);
    return value != nullptr && *value != '\0';
  };
  if (!configured("SLURM_JOB_ID") && !configured("SLURM_JOBID"))
    return;

  const auto positive_integer = [](const char* value, bool thread_list = false)
  {
    if (value == nullptr || *value == '\0') return 0;
    char* end = nullptr;
    errno = 0;
    const long count = std::strtol(value, &end, 10);
    while (std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (errno != 0 || end == value || count < 1 || count > INT_MAX ||
        (*end != '\0' && !(thread_list && *end == ','))) return 0;
    return static_cast<int>(count);
  };
  const int allocated = positive_integer(std::getenv("SLURM_CPUS_PER_TASK"));
  if (allocated == 0)
    return; // No per-task allocation to infer safely; retain normal defaults.

  const auto set_default = [&](const char* name, const char* value)
  {
    if (!configured(name) && ::setenv(name, value, 1) != 0)
    {
      std::cerr << "TiberCAD: cannot set " << name << ": " << std::strerror(errno) << std::endl;
      std::exit(EXIT_FAILURE);
    }
  };
  const bool automatic = !configured("OMP_NUM_THREADS");
  const auto count = std::to_string(allocated);
  if (automatic) set_default("OMP_NUM_THREADS", count.c_str());
  const int threads = positive_integer(std::getenv("OMP_NUM_THREADS"), true);

  // A rank started by mpiexec may have a different world size from the SLURM
  // step. Do not change MPI binding policy for a user-specified multi-rank run.
  const char* ranks = nullptr;
  for (const char* name : {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "SLURM_STEP_NUM_TASKS", "SLURM_NTASKS"})
    if (configured(name)) { ranks = std::getenv(name); break; }
  const int rank_count = ranks != nullptr ? positive_integer(ranks) : 1;
  if (threads > 1 && rank_count == 1)
  {
    // These are fallback policies only. An explicit affinity/pinning setting
    // remains authoritative, including settings inherited from a site module.
    set_default("I_MPI_PIN", "0");
    set_default("OMPI_MCA_hwloc_base_binding_policy", "none");
    set_default("PRTE_MCA_hwloc_default_binding_policy", "none");
    if (!configured("OMP_PLACES") && !configured("GOMP_CPU_AFFINITY") && !configured("KMP_AFFINITY"))
      set_default("OMP_PROC_BIND", "FALSE");
  }
#ifdef _OPENMP
  // Some OpenMP runtimes read OMP_NUM_THREADS before main. Update the ICV as
  // well as the environment when we inferred it, preserving explicit lists.
  if (automatic) omp_set_num_threads(allocated);
  if (!configured("OMP_DYNAMIC"))
  {
    set_default("OMP_DYNAMIC", "FALSE");
    omp_set_dynamic(0);
  }
#endif
#endif
}


void
TiberCad::init(const std::string& inputfile)
{
  if (_is_initialized)
    return;

  // read TIBERCADROOT from environment
  char* root = getenv("TIBERCADROOT");
  if (root != NULL)
    _tiberroot = std::string(root);

  Messages::debug("Using TIBERCADROOT=" + _tiberroot);

  if (_tiberroot.size() != 0)
  {
    // setup default database search path
    Database::set_default_search_path(_tiberroot + "/materials");

    // setup DLLoader paths
#ifdef _WIN32
    DLLoader::set_library_path(_tiberroot + "/modules");
#elif defined(__APPLE__)
    DLLoader::set_library_path(_tiberroot + "/modules");
    DLLoader::set_library_path(_tiberroot + "/" + ARCH + "/modules");
#else
    DLLoader::append_to_library_path(_tiberroot + "/" + ARCH + "/modules");
#ifdef DEBUG
    DLLoader::prepend_to_library_path(_tiberroot + "/" + ARCH + "/modules/debug");
#endif
#endif
    char* modelpath = getenv("TIBERMODULEPATH");
    if (modelpath != NULL)
      DLLoader::prepend_to_library_path(modelpath);
  }


  // to the libraries we hand empty cmdline!
  __empty_argv[0] = __executable;
  __empty_argv[1] = __option;

  // libMesh's task scheduler and explicit module OpenMP regions are separate.
  // A serial libMesh build must not force module OpenMP kernels to one thread.
  const int omp_procs = omp_get_max_threads();
#if defined(LIBMESH_USING_THREADS) && LIBMESH_USING_THREADS
  const int libmesh_threads = omp_procs;
#else
  const int libmesh_threads = 1;
#endif
  _libmeshinit = new libMesh::LibMeshInit(__empty_argc, __empty_argv, _mpi_comm.get(), libmesh_threads);
  omp_set_num_threads(omp_procs);

  // do not pass all arguments to slepc
  __empty_argc = 1;
  EigenSolver::slepc_init(__empty_argc, __empty_argv, _mpi_comm.get());

  PetscPopSignalHandler();


  // now create a TiberCAD Control object
  _control = new Control();
 
  std::string infile(inputfile);
#if defined(__CYGWIN__)
    // we first convert the filename to something more UNIX like
    Utils::convert_win32_path_to_posix(infile);
#endif

  _control->set_inputfile(infile);
  _control->init();

  _is_initialized = true;
}



void
TiberCad::run(void)
{
  if (!_is_initialized)
    throw InitFailedException("TiberCAD library is not initialized!");


  _control->run_simulation();
}



void
TiberCad::cleanup(void)
{
  if (!_is_initialized)
    return;

  // close EigenSolver
  EigenSolver::slepc_done();

  delete _control;

  // close libMesh and return
  delete _libmeshinit;

  _mpi_comm.clear();

  delete [] __empty_argv;

  _is_initialized = false;
}


double
TiberCad::get_global_time(void)
{
  return _control->get_time();
}


const std::string&
TiberCad::get_output_dir(void)
{
  return _control->get_output_dir();
}



std::string
TiberCad::get_filename_suffix(void)
{
  std::string suffix_str;
  std::list<std::string>::const_iterator it(_filename_suffix.begin());
  const std::list<std::string>::const_iterator end(_filename_suffix.end());
  for ( ; it != end; ++it)
    suffix_str += "_" + *it;

  return suffix_str;
}


void
TiberCad::clear_filename_suffix(void)
{
  _filename_suffix.clear();
}


void
TiberCad::append_to_filename_suffix(const std::string& suffix)
{
  if (suffix.size() != 0)
    _filename_suffix.push_back(suffix);
}



void
TiberCad::prepend_to_filename_suffix(const std::string& suffix)
{
  if (suffix.size() != 0)
    _filename_suffix.push_front(suffix);
}


void
TiberCad::drop_first_filename_suffix(void)
{
  if (_filename_suffix.size() != 0)
    _filename_suffix.pop_front();
}


void
TiberCad::drop_last_filename_suffix(void)
{
  if (_filename_suffix.size() != 0)
    _filename_suffix.pop_front();
}
