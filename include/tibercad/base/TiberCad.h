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
 * \file TiberCad.h
 * \brief Public tiberCAD API header.
 *
 * \note This header is part of the public tiberCAD API.
 *       API version: 3.5
 */

// This header is part of the public tibercad API

#ifndef TC_TIBERCAD_H
#define TC_TIBERCAD_H

#include "tibercad/base/tiber_dll.h"

#include <string>
#include <list>

#include "libmesh/parallel.h"

class Control;

namespace libMesh
{
class LibMeshInit;
}


//! Entry point and generic stuff for TiberCAD
class TiberCad
{

  public:

    //! The statistics to be used
    enum Statistics
    {
      BOLTZMANN,     /*!< Boltzmann statistics */
      FERMIDIRAC,    /*!< Fermi-Dirac statistics */
      BOSEEINSTEIN   /*!< Bose-Einstein statistics */
    };


    //! Types of symmetries
    enum Symmetry
    {
        NONE,         /*!< no special symmetry */
        CYLINDRICAL   /*!< cylinder symmetry */
    };


    //! Constructor
    /*
     * \param mpi_comm the MPI communicator we should use
     */
    TiberCad(MPI_Comm mpi_comm);


    //! Destructor
    ~TiberCad(void);



    //! Explicitly prepare CUDA ordering before MPI_Init, if desired by a client.
    /*!
     * The executable does not call this automatically. CPU thread counts,
     * dynamic teams and launcher affinity are never changed here.
     */
    static void prepare_parallel_environment(void);

    //! Original OpenMP budget, without overriding libMesh's runtime policy.
    /*!
     * Used by modules which manage their own scoped worker teams. If the
     * current limit differs from the post-libMesh value, use that limit;
     * otherwise return the pre-libMesh snapshot. No ICV is modified.
     */
    static int openmp_thread_budget(void);


    //! An initialization routine
    /*!
     * This routine calls init() of libmesh and other libraries, if needed.
     */
    void init(const std::string& inputfile);

    //! A cleanup routine
    /*!
     * This routine calls close() of libmesh and other libraries, if needed
     */
    void cleanup(void);


    //! Start simulations
    void run(void);


    //! Get the current global time (i.e. simulation time coordinate)
    static double get_global_time(void);


    //! The full TiberCAD version string
    /*!
     * The version string includes a git revision string, the branch name
     * and optionally the compilation date.
     */ 
    static std::string version_string(bool include_compilation_date = false);


    //! The architecture as string
    static std::string arch_string(void);


    //! The compilation date
    static const std::string& compilation_date(void);


    //! The compilation system
    static const std::string& compilation_system(void);


    //! Last modification date
    static const std::string& last_modification(void);


    //! The software revision version number
    static const std::string& software_revision(void);


    //! The full git commit hash of the code that produced this build
    static const std::string& git_hash(void);


    //! The git branch name
    static const std::string& git_branch(void);


    //! Get the directory where to put output files
    static const std::string& get_output_dir(void);


    //! Get the complete suffix for the output filenames
    static std::string get_filename_suffix(void);


    //! Clear the suffix for the output filenames
    static void clear_filename_suffix(void);


    //! Append something to the suffix for the output filenames
    /*!
     * The filename suffix will be appended to all output files which
     * contain plot data.
     * The suffix itself will be prepended by a '_'
     */
    static void append_to_filename_suffix(const std::string& suffix);


    //! Prepend something to the suffix for the output filenames
    /*!
     * The filename suffix will be appended to all output files which
     * contain plot data.
     * The suffix itself will be prepended by a '_'
     */
    static void prepend_to_filename_suffix(const std::string& suffix);


    //! Delete the first output filename suffix part
    static void drop_first_filename_suffix(void);


    //! Delete the last output filename suffix part
    static void drop_last_filename_suffix(void);


    //! Get our MPI Communicator
    static libMesh::Parallel::Communicator& get_mpi_comm(void);



  private:

    //! The TiberCAD subversion release number
    static const std::string _git_revision;

    //! The full git commit hash of the code that produced this build
    static const std::string _git_hash;


    //! Last modified date
    static const std::string _git_modified;


    //! The git branch name of the code that produced this build
    static const std::string _git_branch;

    //! Compilation date
    static const std::string _compilation_date;


    //! Compilation system
    static const std::string _compilation_system;


    //! A counter to assure that there is only one instance of this class
    static unsigned int _object_counter;

    //! Control variable to check whether we are initialized
    static bool _is_initialized;


    //! The installation root directory
    /*!
     * This is read from the environment
     */
    static std::string _tiberroot;

    //! The flow control object
    static Control* _control;

    //! The libmesh entry point
    libMesh::LibMeshInit* _libmeshinit;


    //! The list from which the filename suffix gets constructed
    static std::list<std::string> _filename_suffix;


    //! This is our MPI communicator
    static libMesh::Parallel::Communicator _mpi_comm;


};


#endif // TC_TIBERCAD_H
