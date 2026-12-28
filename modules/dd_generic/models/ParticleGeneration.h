/*  
 * This file is part of the tiberCAD module dd_generic.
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
 * along with tiberCAD. If not, see <http://www.gnu.org/licenses/>.
 */

/*!
 * \file ParticleGeneration.h
 * \brief tiberCAD dd_generic module header.
 *
 * \note This file is part of module dd_generic.
 */


#ifndef TC_PARTICLEGENERATION_H
#define TC_PARTICLEGENERATION_H

#include "RecombinationModelInterface.h"
#include "tibercad/base/TypeDefs.h"
#include "vector_value.h"


//! Pair generation due to the passage of a high energy particle
/*!
 * The generation rate follows the energy loss of the particle along
 * its path,
 * \f[
 *   G(x) = m \frac{A}{E_p} \left(\frac{x_p - (x - x_0)}{x_p}\right)^{-b}
 * \f]
 * for \f$ 0 \le x - x_0 < x_p \f$ and zero otherwise.
 * Here \f$ x \f$ is the coordinate along the beam direction,
 * \f$ x_0 \f$ the coordinate where the beam enters the material,
 * \f$ x_p \f$ the penetration depth (range), \f$ A \f$ the energy
 * release per cm, \f$ E_p \f$ the pair generation energy and
 * \f$ m \f$ a multiplier (e.g. the particle flux density).
 *
 * Options:
 *  - \c A: energy release per unit length [eV/cm]
 *  - \c Ep: pair generation energy [eV]
 *  - \c x0: entry coordinate along the beam direction [mesh units]
 *  - \c xp: penetration depth [mesh units]
 *  - \c b: exponent
 *  - \c direction: beam direction (default (1,0,0))
 *  - \c multiplier: a multiplier (default 1)
 *
 * As for the optical generation, either one carrier (e.g. exciton) or
 * two carriers (pair generation between two bands) can be given.
 */
class TC_DLLOCAL ParticleGeneration : public RecombinationModelInterface
{

  public:

    //! Destructor
    virtual ~ParticleGeneration(void) {};


  protected:

    //! Constructor
    ParticleGeneration(const ModelOptions& options);

    //! \copydoc RecombinationModelInterface::do_init()
    virtual void do_init(void) override;

    //! \copydoc RecombinationModelInterface::calculate_rate_and_derivatives()
    virtual void calculate_rate_and_derivatives(std::vector<double>& R,
        std::vector<std::vector<double>>& dPotentials) override;


  private:

    //! Energy release per cm
    double _A;

    //! Pair generation energy
    double _Ep;

    //! Entry coordinate of the beam
    double _x0;

    //! Penetration depth
    double _xp;

    //! Exponent
    double _b;

    //! A multiplier
    double _multiplier;

    //! Beam direction (normalized)
    libMesh::RealVectorValue _direction;

};



//
// inline methods
//

inline
ParticleGeneration::ParticleGeneration(const ModelOptions& options)
  : RecombinationModelInterface(options),
    _A(0.0),
    _Ep(1.0),
    _x0(0.0),
    _xp(1.0),
    _b(0.0),
    _multiplier(1.0),
    _direction(1.0, 0.0, 0.0)
{
}



#endif // TC_PARTICLEGENERATION_H
