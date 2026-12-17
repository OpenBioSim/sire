/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2007   Christopher Woods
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

#include <Python.h>
#include <boost/python.hpp>

#include <QSet>
#include <QVector>

#include <boost/tuple/tuple.hpp>

#include "Base/convertpackedarray.hpp"
#include "Helpers/convertdict.hpp"
#include "Helpers/convertlist.hpp"
#include "Helpers/convertset.hpp"
#include "Helpers/tuples.hpp"

#include "SireUnits/dimensions.h"
#include "SireUnits/generalunit.h"

#include "SireBase/packedarray2d.hpp"

using namespace SireUnits;

using boost::python::register_tuple;

void register_SireUnits_containers()
{
    register_list<QVector<Dimension::Charge>>();
    register_list<QVector<Dimension::Mass>>();
    register_list<QVector<Dimension::MolarMass>>();
    register_list<QVector<Dimension::Length>>();
    register_list<QVector<Dimension::MolarEnergy>>();
    register_list<QVector<Dimension::Angle>>();
    register_list<QVector<Dimension::Time>>();
    register_list<QVector<Dimension::Quantity>>();

    register_list<QVector<Dimension::HarmonicBondConstant>>();
    register_list<QVector<Dimension::HarmonicAngleConstant>>();

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    register_list<QList<Dimension::Charge>>();
    register_list<QList<Dimension::Mass>>();
    register_list<QList<Dimension::MolarMass>>();
    register_list<QList<Dimension::Length>>();
    register_list<QList<Dimension::MolarEnergy>>();
    register_list<QList<Dimension::Angle>>();
    register_list<QList<Dimension::Time>>();
    register_list<QList<Dimension::Quantity>>();

    register_list<QList<Dimension::HarmonicBondConstant>>();
    register_list<QList<Dimension::HarmonicAngleConstant>>();

    register_list<QList<Dimension::GeneralUnit>>();
#endif
    register_list<QVector<Dimension::GeneralUnit>>();
    register_list<QVector<QVector<Dimension::GeneralUnit>>>();
    register_dict<QHash<QString, Dimension::GeneralUnit>>();

    register_PackedArray<SireBase::PackedArray2D<Dimension::Charge>>();
    register_PackedArray<SireBase::PackedArray2D<Dimension::Mass>>();
    register_PackedArray<SireBase::PackedArray2D<Dimension::MolarMass>>();
}
