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
 * \file KspaceIntegration.C
 * \brief tiberCAD API implementation.
 */


// Basic include files needed for the mesh functionality.
#include "libmesh/mesh_base.h"
#include "libmesh/fe.h"
#include "libmesh/fe_interface.h"
// Define generic quadrature rules.
#include "libmesh/quadrature.h"
#include "libmesh/quadrature_gauss.h"
#include "libmesh/quadrature_trap.h"

// For mesh refinement
#include "libmesh/mesh_refinement.h"
#include "libmesh/kelly_error_estimator.h"

#include "tibercad/kintegration/KspaceIntegration.h"

#include "tibercad/base/SimulationOptions.h"
#include "tibercad/io/Messages.h"

using namespace std;

KspaceIntegration::KspaceIntegration(const ModelOptions& options, 
                                     const libMesh::Parallel::Communicator& k_comm)
 : TiberModelObject(options),
 _kspace(nullptr)
{
  kspace_comm.duplicate(k_comm);
}

//-------------------------------------------------------//
KspaceIntegration::~KspaceIntegration()
{
  delete _kspace;
}


unsigned int
KspaceIntegration::get_k_space_dimension(void) const
{
  return _kspace->dimension();
}


map<Point, double>
KspaceIntegration::get_kpoints_and_weights(void)
{
  map<Point, double> k_points;

  const libMesh::MeshBase* kmesh =  _kspace->get_k_mesh();
  unsigned int k_dim = kmesh->mesh_dimension();

  double factor = opt.normalization_volume;
  for (short i = 0; i < k_dim; i++)  factor /= (2.0 * M_PI);
  factor *= _kspace->get_degeneracy_factor() * opt.degeneracy;

  // For Gamma point calculations return just the Gamma point
  if (k_dim == 0)
  {
    Point kp;
    for (int i = 0; i<3; i++) kp(i) = 0.0;
    k_points[kp] = 1.0 * factor;
    return k_points;
  }

  std::unique_ptr<libMesh::FEBase> fe( libMesh::FEBase::build(k_dim, libMesh::FEType(fem_order) ));
  std::unique_ptr<libMesh::QBase> qrule(libMesh::QBase::build(quadrature_type, k_dim, integration_order));
  fe->attach_quadrature_rule(qrule.get());
  const std::vector<Real>& JxW = fe->get_JxW();
  const std::vector<Point>& q_point = fe->get_xyz();

  MeshBase::const_element_iterator it_k_space= kmesh->active_local_elements_begin();
  const MeshBase::const_element_iterator it_k_end  = kmesh->active_local_elements_end();

  for ( ; it_k_space != it_k_end ; ++it_k_space) //loop over k space elements
  {
    const KElem* kelem = *it_k_space;
    KMeshToIntegratedValue::iterator it_k_elem;

    fe->reinit(kelem);

    for (unsigned int qp=0; qp<q_point.size(); qp++)
    {

      const auto point = quadrature_type == libMesh::QTRAP ?
          _kspace->canonical_point(q_point[qp]) : q_point[qp];
      k_points[point] += JxW[qp] * factor;
    }
  }

  return k_points;
}


map<DofField, double>
KspaceIntegration::broadcast_kpoints(libMesh::Parallel::Communicator& comm, map<Point, double>& kpoints)
{

  // Broadcast the kpoints
  // For some reason it does not compile when broadcasting the Point object. 
  // For now we broadcast a map built with std::vectors
  map<DofField, double> std_kpoint_map;

  map<Point, double>::iterator kp_it(kpoints.begin());
  const map<Point, double>::iterator kp_end(kpoints.end());
  for (; kp_it != kp_end; kp_it++)
  {
    Point kp = kp_it->first;
    double w = kp_it->second;

    DofField std_kp(3);

    std_kp[0] = kp(0);
    std_kp[1] = kp(1);
    std_kp[2] = kp(2);

    std_kpoint_map[std_kp] = w;

  }

  comm.broadcast(std_kpoint_map);

  return std_kpoint_map;
}


std::vector<int>
KspaceIntegration::distribute_kpoints(const libMesh::Parallel::Communicator& comm, const map<DofField, double>& kpoints, 
                                      bool& uneven_distributed)
{
  int n_procs = comm.size();
  int id = comm.rank();
  
  int n_global_kpoints = kpoints.size();

  int n_local_kpoints = n_global_kpoints / n_procs;
  
  int res = n_global_kpoints - n_local_kpoints*n_procs;
  if (res > 0) n_local_kpoints++;

  std::ostringstream os;
  os << "(KIntegration) Distribute " << n_global_kpoints 
  << " k-points over " << n_procs << " processes.";
  Messages::info(os.str());
  
  std::vector<int> local_indices(n_local_kpoints, -1);

  int index = 0;
  for (int iK=0; iK<n_global_kpoints; iK++)
  {
    if ((iK-id)%n_procs == 0)
    {
      local_indices[index] = iK;
      index++;
    }
  }

  // Look for any eventual leftover -1 (could happen if kpoints are not evenly distributed)
  // For NEGF this is cause of error, return a flag to deal with it
  uneven_distributed = std::any_of(local_indices.begin(), local_indices.end(), [](int i) {return i == -1;});

  // Remove any eventual leftover -1 (for some modules this is ok)
  local_indices.erase(std::remove(local_indices.begin(), local_indices.end(), -1), local_indices.end());
  
  return local_indices;

}


map<DofField, double>
KspaceIntegration::get_local_kpoints(map<DofField, double>& global_kpoints, const std::vector<int>& local_k_indices)
{
  // Use local_k_indices to create local map of kpoints
  map<DofField, double> local_kpoints;
  int local_index = 0;
  int global_index = 0;

  map<DofField, double>::iterator kp_it(global_kpoints.begin());
  const map<DofField, double>::iterator kp_end_global(global_kpoints.end());
  for ( ; kp_it != kp_end_global; ++kp_it)
  {
    if (global_index == local_k_indices[local_index])
    {
      local_kpoints[kp_it->first] = kp_it->second;
      local_index++;
    }
    global_index++;
  }

  return local_kpoints;
}


//-------------------------------------------------------//
void KspaceIntegration::calculate_density()
{

  int verbose = get_option("verbose",SimulationOptions::verbose());

  const libMesh::MeshBase* kmesh =  _kspace->get_k_mesh();

  /*
   * New approach:
   *
   * 1. loop over elements, get k-points and weights
   * 2. loop over k-points and build weighted sums
   *
   * Currently this does not allow refinement.
   *
   * Default is the old one, allowing for refinement.
   */

  map<Point, double> k_points;


  unsigned int k_dim = kmesh->mesh_dimension();

  real_space_density.clear();

  double error_value;

  // if k space is 0-dim, calculate and return
  if (k_dim == 0)
  {
    calculate_for_k_point(Point(0), Point(0), real_space_density, error_value);
    return;
  }

  //-----------------------------------------------------------

  std::unique_ptr<libMesh::FEBase> fe( libMesh::FEBase::build(k_dim, libMesh::FEType(fem_order) ));

  std::unique_ptr<libMesh::QBase> qrule(libMesh::QBase::build(quadrature_type, k_dim, integration_order));

  fe->attach_quadrature_rule(qrule.get());

  const std::vector<Real>& JxW = fe->get_JxW();

  const std::vector<Point>& q_point = fe->get_xyz();


  MeshBase::const_element_iterator it_k_space= kmesh->active_local_elements_begin();
  const MeshBase::const_element_iterator it_k_end  = kmesh->active_local_elements_end();


  double factor = opt.normalization_volume;
  for (short i = 0; i < k_dim; i++)  factor /= (2.0 * M_PI);
  factor *= _kspace->get_degeneracy_factor() * opt.degeneracy;


  //std::vector<unsigned int> dof_indices;
  // ------- INTEGRATION --------------------------------------------------------

  dens_at_k_elem.clear();
  dens_at_k_point.clear();
  real_space_density.clear();      


  for ( ; it_k_space != it_k_end ; ++it_k_space) //loop over k space elements
  {
    const KElem* kelem = *it_k_space;
    KMeshToIntegratedValue::iterator it_k_elem;

   
    // Skipping elements already computed in a previous mesh refin steps
    // error_estimator == map<KMesh,double>;
    it_k_elem = error_estimator.find(kelem);

    if (it_k_elem == error_estimator.end())
    {

      fe->reinit(kelem);

      for (unsigned int qp=0; qp<q_point.size(); qp++)
      {

        if (quadrature_type == libMesh::QTRAP)
          k_points[_kspace->canonical_point(q_point[qp])] += JxW[qp] * factor;


        if (this->quadrature_type == libMesh::QGAUSS)
        {
          double error_value;
          //dens_at_k_point.clear();

          ostringstream os;
          os << "k = (" << q_point[qp](0) << ", " << q_point[qp](1) << ", " <<
              q_point[qp](2) << "), w = " << (JxW[qp] * factor) << endl;
          Messages::info(os.str());
          calculate_for_k_point(q_point[qp], q_point[qp], dens_at_k_point, error_value);

          // build the map between k-points and the integrated error quantity
          error_estimator[kelem] += error_value * JxW[qp] * factor;

          //std::cout<<"dens_at_k_point: "<<dens_at_k_point.size()<<std::endl;

          // add quad point contrib for every real-space element-------------
          if (dens_at_k_elem.size() == 0)
          {
            dens_at_k_elem.resize(dens_at_k_point.size());

            for(unsigned int el=0; el < dens_at_k_point.size(); el++)
              dens_at_k_elem[el] = dens_at_k_point[el] * JxW[qp] * factor;
          }
          else
          {
            for(unsigned int el=0; el < dens_at_k_point.size(); el++)
              dens_at_k_elem[el] += dens_at_k_point[el] * JxW[qp] * factor;
          }
        }
      }  //qp sum (dens_at_k_elem is computed)

      if (this->quadrature_type == libMesh::QGAUSS)
      {

        if (verbose > 3)
          std::cout << "Contribution at k-element  "<<error_estimator[kelem]<<"\n";

        // either register on a map (density_at_k) or update immediatly real_space_dens
        if (opt.k_domain_refinement)
          density_at_k.insert(pair<const KElem*, DofField >(kelem, dens_at_k_elem));
        else
        {
          if (real_space_density.size() == 0 )
          {
            real_space_density.reserve(dens_at_k_elem.size());

            for(unsigned int el=0; el <dens_at_k_elem.size(); el++) 
              real_space_density.push_back(dens_at_k_elem[el]);
          }
          else
          {
            for(unsigned int el=0; el <dens_at_k_elem.size(); el++) 
              real_space_density[el] += dens_at_k_elem[el];
          }
        }
        //std::cout<<"dens_at_k_elem: "<<dens_at_k_elem.size()<<std::endl;
        dens_at_k_elem.clear();
      }
    } // if new k_elem

  } // end loop on active kelem



  if (this->quadrature_type == libMesh::QTRAP)
  {
    
    map<DofField, double> global_kpoints = broadcast_kpoints(kspace_comm, k_points);
    bool uneven_distributed; //This flag is necessary for NEGF
    std::vector<int> local_k_indices = distribute_kpoints(kspace_comm, global_kpoints, uneven_distributed);

    map<DofField, double> local_kpoints = get_local_kpoints(global_kpoints, local_k_indices);

    real_space_density.resize(0);

    map<DofField, double>::iterator kp_it = local_kpoints.begin();
    const map<DofField, double>::iterator kp_end_local(local_kpoints.end());

    for ( ; kp_it != kp_end_local; ++kp_it)
    {
      double error_value;
      const DofField& std_kp = kp_it->first;

      //Re-assign the std::vector point to the libMesh point
      const Point kp(std_kp[0], std_kp[1], std_kp[2]);

      ostringstream os;
      os << "k = (" << kp(0) << ", " << kp(1) << ", " << kp(2) <<
          "), w = " << kp_it->second << endl;
      Messages::info(os.str());
      calculate_for_k_point(kp, kp, dens_at_k_point, error_value);

      // resize if needed
      real_space_density.resize(dens_at_k_point.size(), 0.0);

      for(unsigned int i = 0; i < dens_at_k_point.size(); i++)
        real_space_density[i] += kp_it->second * dens_at_k_point[i];

    }
  }

  //--------------------------------------------------------------------------//
  if (opt.k_domain_refinement)
  {
    MeshBase::const_element_iterator it_k_space = kmesh->active_local_elements_begin();
    const MeshBase::const_element_iterator it_k_end = kmesh->active_local_elements_end();

    for ( ; it_k_space != it_k_end ; ++it_k_space)
    {
      const KElem* kel = *it_k_space;

      DofField& dens_at_k_elem = density_at_k[kel];

      if (real_space_density.empty())
        real_space_density.resize(dens_at_k_elem.size(), 0.0);

      for(unsigned int el=0; el <dens_at_k_elem.size(); el++) 
             real_space_density[el] += dens_at_k_elem[el];
    }

  }

  // it might happen that some process has no k elements. In that case
  // we have to resize the vector manually
  int len = real_space_density.size();
  unsigned int max_id;
  kspace_comm.maxloc(len, max_id);
  if (real_space_density.size() < static_cast<unsigned int>(len))
    real_space_density.resize(len, 0.0);

  kspace_comm.sum(real_space_density);

  //std::cout<<"density: "<<real_space_density.size()<<std::endl;

}


//-------------------------------------------------------------------------------//
void KspaceIntegration::calculate_convergent_density()
{

  int verbose = get_option("verbose",SimulationOptions::verbose());

  libMesh::MeshBase* kmesh = _kspace->get_k_mesh();
  //kmesh->print_info();

  if (verbose>1)
 	 cout <<"(KIntegration) Calculate k-integral "<<endl;

  density_at_k.clear();

  error_estimator.clear();

  calculate_density();


  if (opt.k_domain_refinement)
  {

    if (verbose > 1)
      std::cout << "Simulation " << get_name() << " " << "is performing k space refinement\n";

    libMesh::MeshRefinement mesh_refinement(*kmesh);

    double norm_of_error = opt.relative_accuracy + 1.0;

    while(norm_of_error > opt.relative_accuracy)
    {
      if (opt.uniform_refinement)
       	mesh_refinement.uniformly_refine(1);
      else
      {

	libMesh::ErrorVector error = libMesh::ErrorVector(kmesh->n_elem(), kmesh);

	estimate_error_for_refinement(error);

	mesh_refinement.refine_fraction() = opt.refine_fraction;

	mesh_refinement.max_h_level() = opt.maximum_ref_level;

	mesh_refinement.coarsen_fraction() = 0.0;

	if (verbose > 3)
	{
	  cout << "\nError vector:  " << error.size() << "\n";
	  for (unsigned int i = 0; i < error.size(); i++ )
	    cout << setprecision(10) <<  error[i] << "\n";
	}

	mesh_refinement.flag_elements_by_error_fraction(error);

	mesh_refinement.refine_and_coarsen_elements();

	if (verbose > 1)
	{
	  cout << "\nThe new mesh: \n";
	  kmesh->print_info();
	}

	old_density = real_space_density;

	//real_space_density.clear();

	calculate_density();

	norm_of_error = estimate_error();

	if (verbose > 1)
	  std::cout <<  "\n\n Relative Error: " << norm_of_error<<"\n"<<std::endl;

      } // h-refinement

    } //refinement loop

  }//end of refinement block

}

//------------------------------------------------------------------------------------//

void KspaceIntegration::parse_options( )
{

  const ModelOptions& mod_opt = get_options();

  fem_order = libMesh::FIRST;

  string quad_type = mod_opt.get_option("quadrature_rule", "gaussian");
  quad_type = mod_opt.get_option("quadrature_type", quad_type);

  if(quad_type == "gaussian") quadrature_type = libMesh::QGAUSS;
  else if(quad_type == "trapezoidal") quadrature_type = libMesh::QTRAP;
  else throw  InitFailedException("Kspace: unsupported quadrature type: "+quad_type+"\n" ); 

  string int_order = mod_opt.get_option("quadrature_order","third");

  if(int_order == "first") integration_order = libMesh::FIRST;
  else if(int_order == "second") integration_order = libMesh::SECOND;
  else if(int_order == "third") integration_order = libMesh::THIRD;
  else if(int_order == "fourth") integration_order = libMesh::FOURTH;
  else if(int_order == "fifth") integration_order = libMesh::FIFTH;
  else if(int_order == "sixth") integration_order = libMesh::SIXTH;
  else if(int_order == "seventh") integration_order = libMesh::SEVENTH;
  else if(int_order == "eighth") integration_order = libMesh::EIGHTH;
  else throw  InitFailedException("Kspace: unsupported quadrature order: "+int_order+"\n" );   

  opt.normalization_volume = mod_opt.get_option("normalization_volume", 1.0);

   
  opt.uniform_refinement   = mod_opt.get_option("uniform_refinement",false);

  opt.refine_fraction      = mod_opt.get_option("refine_fraction", 0.3);
  opt.maximum_ref_level    = mod_opt.get_option("maximum_ref_level", 3);
  opt.relative_accuracy    = mod_opt.get_option("relative_accuracy", 1e-2);

  opt.degeneracy                = mod_opt.get_option("degeneracy",1);
  opt.k_domain_refinement       = mod_opt.get_option("refine_k_space", false);
  if ((quadrature_type == libMesh::QTRAP) && opt.k_domain_refinement)
  {
    Messages::warning("k-mesh refinement is not supported for trapezoidal quadrature.");
    opt.k_domain_refinement = false;
  }
  opt.log_output                = mod_opt.get_option("log_output",  false);

  //additional_name_suffix  = mod_opt.get_option("suffix", "");

  //cout<<"done"<<endl;

}
//------------------------------------------------------------------------------------//

void KspaceIntegration::do_solve( )
{

  calculate_convergent_density();

}

//--------------------------------------------------------------------------------------//
void KspaceIntegration::do_init(void)
{
  
  ModelOptions kopts(get_options());
  
  if (has_option("number_of_elements"))
  {
    std::vector<unsigned int>  num_nodes;
    get_option("number_of_elements",num_nodes);
    for(unsigned int i = 0; i < num_nodes.size(); i++)
      if(num_nodes[i]>0) ++num_nodes[i];
    kopts.set_option("number_of_nodes", num_nodes); 
  }
  
  if (get_option("gamma_point_calculation",false))
  { 
    unsigned int dim = get_option("k_space_dimension",0);
    std::vector<unsigned int>  n_nodes(dim,0);
    for (unsigned int i = 0; i<dim; i++) n_nodes[i] = 1;
    //ModelOptions new_opts;
    kopts.set_option("number_of_nodes",n_nodes);
    kopts.set_option("wedge","all");
    kopts.set_option("quadrature_order", "first");
    kopts.set_option("k_space_dimension", 0);
    //set_options(new_opts);

    Messages::info("Doing Gamma point calculation");
  }
  else
  {
    unsigned int dim = get_option("k_space_dimension", 0);
    ostringstream os;
    os << "Setting up " << dim << "-dimensional k-space";
    Messages::info(os.str());
  }
  
  
  // few sanity checks that Kspace has options for initialization
  //if( !kopts.find_option("mesh_units"))
  //  throw InitFailedException("K-integration internal error: mesh_units must be initialized");
  
  if( !kopts.find_option("k_space_dimension"))
    throw InitFailedException("K-integration internal error: k_space_dimension must be initialized");

  if (!kopts.find_option("number_of_nodes") && !kopts.find_option("k_spacing"))
    throw InitFailedException("K-integration requires number_of_elements, number_of_nodes, or k_spacing.");

  // Create a parallel communicator by splitting the Device communicator (larger than mesh_comm)
  // All nodes with same id (color) of the mesh_communicator have to compute the same k-point
  // unsigned int color = mesh_comm.rank();
  // device_comm.split(color, 0, kspace_comm);

  _kspace = new Kspace(kopts, kspace_comm);

  if(_kspace == NULL)
    throw InitFailedException("Could not initialize k-space");
  

  parse_options();

  {
    ostringstream os;
    os << "cell volume for normalization : " <<
        opt.normalization_volume << " nm";
    switch (_kspace->dimension())
    {
      case 2:
        os << "^2";
        break;
      case 3:
        os << "^3";
        break;
      default:
        break;
    }
    Messages::info(os.str());
  }

}

//--------------------------------------------------------------------------------------//
void KspaceIntegration::estimate_error_for_refinement(libMesh::ErrorVector& error)
{

  std::fill(error.begin(), error.end(), 0.0);

  const libMesh::MeshBase* kmesh = _kspace->get_k_mesh();

  MeshBase::const_element_iterator       elem_it1  = kmesh->elements_begin();
  const MeshBase::const_element_iterator elem_end1 = kmesh->elements_end();

  for (; elem_it1 != elem_end1; ++elem_it1)
  {
    const KElem* el = *elem_it1;
    const unsigned int el_id = el->id();

    error[el_id] = std::abs(error_estimator[el]); //test
  }

}

//---------------------------------------------------------------------------------
double  KspaceIntegration::estimate_error(void) 
{

  double result;
  double t1 = 0.0; double t2 = 0.0;

  for(unsigned int el=0; el < real_space_density.size(); el++) 
  {

    t1 += real_space_density[el] * real_space_density[el];

    t2 += (real_space_density[el] - old_density[el]) *  
          (real_space_density[el] - old_density[el]);

  }

  result = t2/t1;

  return(result);

}

void
KspaceIntegration::create_communicator(const libMesh::Parallel::Communicator& device_comm,
                                            const libMesh::Parallel::Communicator& mesh_comm,
                                            libMesh::Parallel::Communicator& communicator)
{
  unsigned int color = mesh_comm.rank();
  device_comm.split(color, 0, communicator);
  //communicator.duplicate(device_comm);
}


//--------------------------------------------------------------------------------------//
unsigned int KspaceIntegration::count_elements() const
{
  unsigned int result = 0;

  const libMesh::MeshBase* kmesh = _kspace->get_k_mesh();


  libMesh::MeshBase::const_element_iterator elem_it  = kmesh->active_local_elements_begin();
  const MeshBase::const_element_iterator elem_end = kmesh->active_local_elements_end();

  for (; elem_it != elem_end; ++elem_it)
    result++;

  return result;

}
//=================================================================//
/*std::vector<double>   KspaceIntegration::get_density_in_k_space(void)  const
/{


  const Mesh* kmesh = _kspace->get_k_mesh();


  MeshBase::const_element_iterator       elem_it  = kmesh->active_elements_begin();
  const MeshBase::const_element_iterator elem_end = kmesh->active_elements_end();

  const unsigned int n_active_elements = count_elements();

  vector<double> result( n_active_elements );


  unsigned int j = 0;
  for ( ; elem_it !=  elem_end; ++elem_it )
  {
    const KElem* el = *elem_it;


    KMeshToIntegratedValue::const_iterator it1 = error_estimator.find(el);


    result[j] = it1->second / el->volume();


    j++;
  }


  return(result);

}
*/





