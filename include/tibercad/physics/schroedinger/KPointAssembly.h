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

#ifndef TC_K_POINT_ASSEMBLY_H
#define TC_K_POINT_ASSEMBLY_H

#include "libmesh/point.h"

// Optional provider capability. Keep it separate from EigenvalueProblem:
// inserting virtual methods into that public base changes old plugin vtables.
class KPointAssembly
{
  public:
    virtual ~KPointAssembly() = default;
    // The caller guarantees unchanged structure/material/environment throughout
    // this sweep, and starts every new sweep with reuse_structure=false.
    virtual bool assemble_k_point(const libMesh::Point& point,
        bool reuse_structure = false) = 0;
};

#endif
