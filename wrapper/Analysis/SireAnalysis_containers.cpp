/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2013   Christopher Woods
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

#include "SireAnalysis/bennetts.h"
#include "SireAnalysis/ti.h"
#include "SireMaths/freeenergyaverage.h"

using namespace SireMaths;
using namespace SireAnalysis;

using boost::python::register_tuple;

void register_SireAnalysis_containers()
{
    register_list<QList<Gradients>>();
    register_list<QList<FEPDeltas>>();
    register_list<QList<BennettsRatios>>();
    register_list<QVector<DataPoint>>();
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    register_list<QList<DataPoint>>();
#endif

    register_dict<QMap<double, FreeEnergyAverage>>();
    register_dict<QMap<double, BennettsFreeEnergyAverage>>();
    register_dict<QMap<double, AverageAndStddev>>();
}
