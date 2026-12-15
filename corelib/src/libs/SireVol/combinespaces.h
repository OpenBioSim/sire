/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2009  Christopher Woods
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

#ifndef SIREVOL_COMBINESPACES_H
#define SIREVOL_COMBINESPACES_H

#include "SireBase/combineproperties.h"

#include "combinedspace.h"

SIRE_BEGIN_HEADER

namespace SireVol
{
    class CombineSpaces;
}

SIREVOL_EXPORT QDataStream &operator<<(QDataStream &, const SireVol::CombineSpaces &);
SIREVOL_EXPORT QDataStream &operator>>(QDataStream &, SireVol::CombineSpaces &);

namespace SireVol
{

    using SireBase::Properties;
    using SireBase::PropertyName;

    /** This is a property which creates a SireVol::CombinedSpace object
        of the specified properties (which must all be space objects
        themselves)

        @author Christopher Woods
    */
    class SIREVOL_EXPORT CombineSpaces : public SireBase::ConcreteProperty<CombineSpaces, SireBase::CombineProperties>
    {

        friend SIREVOL_EXPORT QDataStream & ::operator<<(QDataStream &, const CombineSpaces &);
        friend SIREVOL_EXPORT QDataStream & ::operator>>(QDataStream &, CombineSpaces &);

    public:
        CombineSpaces();

        CombineSpaces(const PropertyName &source);
        CombineSpaces(const PropertyName &source0, const PropertyName &source1);

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
        CombineSpaces(const QList<PropertyName> &sources);
#endif
        CombineSpaces(const QVector<PropertyName> &sources);

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
        CombineSpaces(const QList<QString> &sources);
#endif
        CombineSpaces(const QVector<QString> &sources);

        CombineSpaces(const CombineSpaces &other);

        ~CombineSpaces();

        CombineSpaces &operator=(const CombineSpaces &other);

        bool operator==(const CombineSpaces &other) const;
        bool operator!=(const CombineSpaces &other) const;

        static const char *typeName();

        void updateFrom(const Properties &properties);
    };

} // namespace SireVol

SIRE_DECLARE_METATYPE(SireVol::CombineSpaces)

SIRE_EXPOSE_CLASS(SireVol::CombineSpaces)

SIRE_END_HEADER

#endif
