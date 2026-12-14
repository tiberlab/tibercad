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
 * \file Material.C
 * \brief tiberCAD API implementation.
 */


#include "tibercad/physics/Material.h"
#include "tibercad/physics/PhysicalModel.h"
#include "tibercad/physics/Alloy.h"
#include "tibercad/io/Database.h"
#include "tibercad/atomistic/BulkCrystal.h"
#include "tibercad/physics/misc/Dopant.h"
#include "tibercad/io/Messages.h"
#include "tibercad/atomistic/CrystalDefs.h"

#include <memory>



Material::Material(const std::string& name,
    const ModelOptions& options, bool alloy)
  : PhysicalObject(BULK, options),
    _structure("zb"),
    _is_alloy(alloy)
{
  set_name(name);
}



Material::~Material(void)
{
  clear_doping();

  delete _bulk_crystal;

  Messages::debug("Destroyed Material " + get_name());
}



void
Material::setup_doping(void)
{
  // now the doping
  ModelOptions::const_submodel_iterator
      it(get_options().submodels_begin("Doping"));
  ModelOptions::const_submodel_iterator
      end(get_options().submodels_end("Doping"));
  for ( ; it != end; ++it)
  {
    const ModelOptions& opts = it->second;
    add_dopant(Dopant::create(opts.get_name(), opts));
  }
}




void
Material::do_init(void)
{

  setup_doping();

  PhysicalObject::do_init();

  Database& db = get_database();
  db.set_section("conductionband");
  db.get("bloch_states", _cb_bloch_states);
  db.get("atomic_orbitals", _cb_atomic_orbitals);

  db.set_section("valenceband");
  db.get("bloch_states", _vb_bloch_states);
  db.get("atomic_orbitals", _vb_atomic_orbitals);
}






void
Material::set_crystal(BulkCrystal* crystal)
{
  delete _bulk_crystal;
  _bulk_crystal = crystal;
}





void
Material::add_dopant(Dopant* dopant)
{
  if (dopant != NULL)
  {
    if (dopant->get_type() == Dopant::N_TYPE)
      _donors.insert(dopant);
    else
      _acceptors.insert(dopant);
  }

}




Material*
Material::create(const std::string& name, const ModelOptions& options)
{
  ModelOptions resolved(options);
  std::string material_name(name);

  if (options.has_submodel("alloy"))
  {
    ModelOptions alloy_opts(options.submodels_begin("alloy")->second);
    auto component = alloy_opts.submodels_begin("component");
    const auto end = alloy_opts.submodels_end("component");
    if (std::distance(component, end) != 2)
      throw InitFailedException("Currently alloys require exactly two components.");

    alloy_opts.set_option("comp_A", component->second.get_name());
    alloy_opts.set_option("x_A", component->second.get_option("x", 0.5));
    ++component;
    alloy_opts.set_option("comp_B", component->second.get_name());
    alloy_opts.set_option("x_B", component->second.get_option("x", 0.5));
    alloy_opts.set_option("datafile", alloy_opts.get_option("datafile", ""));
    alloy_opts.set_option("alloy", true);

    material_name = alloy_opts.get_name();
    resolved.delete_submodels("alloy");
    resolved += alloy_opts;
    resolved.set_option("material", material_name);
  }

  const Database db(material_name, resolved.get_option("datafile", ""), resolved);
  return create_with_database(material_name, resolved, db);
}


Material*
Material::create_with_database(const std::string& name,
    const ModelOptions& options, const Database& database)
{
  std::unique_ptr<Material> material(database.is_alloy()
      ? Alloy::create(name, options) : new Material(name, options));
  material->preinit(database);
  return material.release();
}


void
Material::preinit(void)
{
  ModelOptions options(get_options());
  if (is_alloy())
    options.set_option("alloy", true);
  const Database db(get_name(), options.get_option("datafile", ""), options);
  preinit(db);
}


void
Material::preinit(const Database& database)
{
  set_database(database);
  _structure = database.get_structure();

  bool hasx = get_options().find_option("x-growth-direction");
  bool hasy = get_options().find_option("y-growth-direction");
  bool hasz = get_options().find_option("z-growth-direction");

  bool use_defaults = !(hasx || hasy || hasz);
  const auto lattice = CrystalDefs::get_bravais_lattice(_structure);

  unsigned int dim = get_option("dimension", 4);
  
  if (dim == 4)
      Messages::warning("Material " + get_name() + " has no mesh dimension "
          "associated. Cannot guess crystal directions.");

  if (use_defaults && (lattice == "aP" || lattice == "hR"))
  {
    // The usual pair of Miller planes is not orthogonal for these cells.
    if (!get_options().find_option("euler_angles"))
      get_options()["euler_angles"] = "(0,0,0)";
  }
  else if (use_defaults)
  {
    get_options()["x-growth-direction"] = "(1,0,0)";
    get_options()["y-growth-direction"] = "(0,1,0)";
  }

  // Read or set default growth directions for primitive hexagonal cells.
  if (lattice == "hP")
  {
    if (use_defaults)
    {
      switch (dim)
      {
        case 3:
          get_options()["y-growth-direction"] = "(-1,2,-1,0)";
          get_options()["z-growth-direction"] = "( 0,0, 0,1)";
          break;

        case 2:
          get_options()["x-growth-direction"] = "(-1,2,-1,0)";
          get_options()["y-growth-direction"] = "( 0,0, 0,1)";
          break;

        case 1:
        default:
          get_options()["y-growth-direction"] = "(-1,2,-1,0)";
          get_options()["x-growth-direction"] = "( 0,0, 0,1)";
          break;
      }
    }

  }

  // read or set default growth directions for rhombohedral
  if (_structure == "rh")
  {
    if (use_defaults)
    {
      switch (dim)
      {
        case 3:
          get_options()["y-growth-direction"] = "(-1,2,-1,0)";
          get_options()["z-growth-direction"] = "( 0,0, 0,1)";
          break;

        case 2:
          get_options()["x-growth-direction"] = "(-1,2,-1,0)";
          get_options()["y-growth-direction"] = "( 0,0, 0,1)";
          break;

        case 1:
        default:
          get_options()["y-growth-direction"] = "(-1,2,-1,0)";
          get_options()["x-growth-direction"] = "( 0,0, 0,1)";
          break;
      }
    }

  }


  do_preinit();

  // the bulk crystal
  // if there is no structure assigned (e.g. air, vacuum,
  // effective media, etc), a nullptr will be returned
  _bulk_crystal = BulkCrystal::create(this, ModelOptions());
  if (_bulk_crystal != nullptr)
  {
    _bulk_crystal->init();
    const Tensor2& rot = _bulk_crystal->get_rotation();

    for (unsigned int i = 0; i < 3; ++i)
      for (unsigned int j = 0; j < 3; ++j)
        _rotation_matrix(i, j) = rot(i+1, j+1);
  }

  fill_species();
}




void
Material::info(void) const
{
  std::ostringstream os;
  Messages m;
  m.indent();

  do_info();

  if (_bulk_crystal != nullptr)
  {
    _bulk_crystal->print_info();
  }

  m.info(os.str());
}


double
Material::get_total_donor_density(void) const
{
  double Nd = 0;
  dopant_iterator it = _donors.begin();
  dopant_iterator end = _donors.end();
  for ( ; it != end; ++it)
    Nd += (*it)->get_doping_density();

  return Nd;
}



double
Material::get_total_acceptor_density(void) const
{
  double Na = 0;
  dopant_iterator it = _acceptors.begin();
  dopant_iterator end = _acceptors.end();
  for ( ; it != end; ++it)
    Na += (*it)->get_doping_density();

  return Na;
}



void
Material::clear_doping(void)
{
  dopant_iterator it = _donors.begin();
  dopant_iterator end = _donors.end();
  for ( ; it != end; ++it)
    delete (*it);

  it = _acceptors.begin();
  end = _acceptors.end();
  for ( ; it != end; ++it)
    delete (*it);

  _donors.clear();
  _acceptors.clear();
}



void
Material::fill_species(void)
{
  //Read and store species belonging to the material.
  //Useful for assigning components to atoms in random alloys
  get_database().set_section("atomistic_structure");
  unsigned int n_species = get_database().get("n_basis_specie", 0);
  unsigned int ctr = 0;
  for (unsigned int i = 1; i <= n_species; i++)
  {
    std::stringstream out;
    out << i; 
    std::string s = out.str();

    Specie tmp(get_database().get("specie_" + s, "None"));
    _species.insert(tmp);

    std::string record = "n_" + s;
    unsigned int n = get_database().get(record.c_str(), 0);
    for (unsigned int j = 0; j < n; ++j)
      _crystal_type_map[++ctr].insert(tmp);
  }
}


bool
Material::has_specie(Specie sp) const
{
  bool has_it = false;

  if (this->is_alloy())
  {
    const Alloy* alloy = static_cast<const Alloy*>(this);
    has_it = alloy->get_component_A()->has_specie(sp);

    if (!has_it)
      has_it = alloy->get_component_B()->has_specie(sp);
  }
  else
    has_it = (_species.find(sp) != _species.end());

  return has_it;
}


bool
Material::is_specie(Specie sp, unsigned int label) const
{
  if (!has_specie(sp))
  {
    Messages::error("Error in is_specie(): specie " +
                    sp.get_string() + "not found in material " + get_name());
    return(false);
  }
  else
  {
    return ( ((_crystal_type_map.find(label))->second).count(sp) > 0 ); 
  }

}

unsigned int
Material::get_label(Specie sp) const
{
  if (has_specie(sp))
  {
    std::map<unsigned int, std::set<Specie>>::const_iterator
      it = _crystal_type_map.begin();
    
    for ( ; it != _crystal_type_map.end(); ++it)
      if ( (it->second).count(sp) > 0 ) return it->first; 
    
  }

  // TODO no magic numbers, please...
  return 255;
}

void
Material::print_species(void) const
{
  std::cout<<"Species: ";
  std::set<Specie>::iterator sp = _species.begin();
  for( ; sp != _species.end(); ++sp)
    std::cout<< (*sp)<<"  ";
  std::cout<<std::endl;
  
  for (unsigned int i=1; i<= _crystal_type_map.size(); i++)
  {
    std::set<Specie>::iterator it =  (_crystal_type_map.find(i)->second).begin();
    std::cout<<i;
    
    for( ; it != (_crystal_type_map.find(i)->second).end(); ++it)
    {
      std::cout<<"  "<< (*it);
    }
    std::cout<<std::endl;
  }
}


