/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2017  Christopher Woods
  *
  *  This program is free software: you can redistribute it and/or modify
  *  it under the terms of the GNU Lesser General Public License as published
  *  by the Free Software Foundation, either version 3 of the License, or
  *  (at your option) any later version.
  *
  *  This program is distributed in the hope that it will be useful,
  *  but WITHOUT ANY WARRANTY; without even the implied warranty of
  *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  *  GNU Lesser General Public License for more details.
  *
  *  You should have received a copy of the GNU Lesser General Public License
  *  along with this program.  If not, see <https://www.gnu.org/licenses/>.
  *
  *  For full details of the license please see the LICENSE file
  *  that should have come with this distribution.
  *
  *  You can contact the authors at https://sire.openbiosim.org
  *
\*********************************************/

#ifndef SIREMOL_ATOMRADICALS_H
#define SIREMOL_ATOMRADICALS_H

#include "atomproperty.hpp"

#include "radical.h"

SIRE_BEGIN_HEADER

namespace SireMol
{

    typedef AtomProperty<SireMol::Radical> AtomRadicals;

}

SIRE_DECLARE_METATYPE(SireMol::AtomRadicals);

SIRE_EXPOSE_ATOM_PROPERTY(SireMol::Radical, SireMol::AtomRadicals)

#ifdef SIRE_INSTANTIATE_TEMPLATES
template class SireMol::AtomProperty<SireMol::Radical>;
#endif

SIRE_END_HEADER

#endif
