/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2013  Christopher Woods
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

#include "SireMaths/sphereproperty.h"

using namespace SireBase;
using namespace SireMaths;

namespace SireMaths
{
    PropertyPtr SIREMATHS_EXPORT wrap(const Sphere &sphere)
    {
        return PropertyPtr(SphereProperty(sphere));
    }

    PropertyPtr SIREMATHS_EXPORT wrap(const QVector<Sphere> &sphere)
    {
        return PropertyPtr(SphereArrayProperty(sphere));
    }

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    PropertyPtr SIREMATHS_EXPORT wrap(const QList<Sphere> &sphere)
    {
        return PropertyPtr(SphereArrayProperty(sphere));
    }
#endif
} // namespace SireMaths

namespace SireBase
{
    template class PODProperty<SireMaths::Sphere>;
    template class PODArrayProperty<SireMaths::Sphere>;
} // namespace SireBase
