/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2026  Lester Hedges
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

#ifndef SIRE_QMETATYPE_H
#define SIRE_QMETATYPE_H

#include <QDataStream>
#include <QMetaType>

namespace Sire
{
    /** Return the ID of the type registered as 'type_name', or 0 if there is none */
    inline int metaTypeId(const char *type_name)
    {
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
        return QMetaType::fromName(type_name).id();
#else
        return QMetaType::type(type_name);
#endif
    }

    /** Save the object 'data' of metatype 'id' to the stream 'ds' */
    inline bool saveMetaType(QDataStream &ds, int id, const void *data)
    {
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
        return QMetaType(id).save(ds, data);
#else
        return QMetaType::save(ds, id, data);
#endif
    }

    /** Load the object 'data' of metatype 'id' from the stream 'ds' */
    inline bool loadMetaType(QDataStream &ds, int id, void *data)
    {
#if QT_VERSION >= QT_VERSION_CHECK(6, 0, 0)
        return QMetaType(id).load(ds, data);
#else
        return QMetaType::load(ds, id, data);
#endif
    }
} // namespace Sire

#endif
