/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) <year>  <name of author>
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
#include <QStringList>
#include <QUuid>
#include <QVector>

#include <boost/tuple/tuple.hpp>

#include "Base/convertpackedarray.hpp"
#include "Helpers/convertdict.hpp"
#include "Helpers/convertlist.hpp"
#include "Helpers/convertset.hpp"

#include "sireqt_headers.h"

#include "Helpers/tuples.hpp"

#include "SireBase/packedarray2d.hpp"

using boost::python::register_tuple;

void register_SireQt_containers()
{
    register_list<QVector<quint32>>();
    register_list<QVector<qint32>>();
    register_list<QVector<quint64>>();
    register_list<QVector<qint64>>();

    register_list<QVector<quint8>>();
    register_list<QVector<qint8>>();

    register_list<QVector<float>>();
    register_list<QVector<double>>();

    register_list<QVector<QVector<double>>>();
    register_list<QVector<QVector<QVector<double>>>>();
    register_list<QVector<QVector<QVector<QVector<double>>>>>();

    register_list<QVector<bool>>();
    register_list<QVector<QVector<bool>>>();

    register_list<QVector<QString>>();
    register_list<QVector<QByteArray>>();

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    register_list<QList<quint32>>();
    register_list<QList<qint32>>();
    register_list<QList<quint64>>();
    register_list<QList<qint64>>();
    register_list<QList<float>>();
    register_list<QList<double>>();
    register_list<QList<QString>>();
    register_list<QStringList>();
    register_list<QList<QByteArray>>();
#endif

    register_list<QList<QUuid>>();

    register_tuple<boost::tuple<double, double>>();
    register_tuple<boost::tuple<double, double, double>>();

    register_tuple<boost::tuple<qint32, qint32>>();
    register_tuple<boost::tuple<qint32, qint32, double, double>>();
    register_tuple<boost::tuple<qint32, qint32, qint32, qint32, qint32>>();
    register_tuple<boost::tuple<QVector<qint32>, QVector<double>, QVector<double>>>();

    register_list<QVector<boost::tuple<qint32, qint32>>>();
    register_list<QVector<boost::tuple<qint32, qint32, double, double>>>();
    register_list<QVector<boost::tuple<qint32, qint32, qint32, qint32, qint32>>>();

    register_dict<QHash<QString, QVector<double>>>();

    register_set<QSet<QString>>();

    register_dict<QMap<QString, QVariant>>();

    register_dict<QHash<QString, QString>>();

    register_set<QSet<qint32>>();
}
