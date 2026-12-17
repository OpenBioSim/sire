/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2007  Christopher Woods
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

#include "SireCAS/errors.h"

using namespace SireCAS;

const char *unregistered_expression::typeName()
{
    return Sire::typeName<unregistered_expression>();
}

const char *unavailable_differential::typeName()
{
    return Sire::typeName<unavailable_differential>();
}

const char *unavailable_integral::typeName()
{
    return Sire::typeName<unavailable_integral>();
}

const char *rearrangement_error::typeName()
{
    return Sire::typeName<rearrangement_error>();
}

const char *invalid_symbol::typeName()
{
    return Sire::typeName<invalid_symbol>();
}

const char *missing_symbol::typeName()
{
    return Sire::typeName<missing_symbol>();
}

static const RegisterMetaType<unregistered_expression> r_unreg;

static const RegisterMetaType<unavailable_differential> r_diff;

static const RegisterMetaType<unavailable_integral> r_int;

static const RegisterMetaType<rearrangement_error> r_rearrange;

static const RegisterMetaType<invalid_symbol> r_invalid_symbol;

static const RegisterMetaType<missing_symbol> r_missing_symbol;
