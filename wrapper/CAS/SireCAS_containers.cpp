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

#include "Helpers/convertdict.hpp"
#include "Helpers/convertlist.hpp"
#include "Helpers/convertset.hpp"
#include "Helpers/tuples.hpp"

#include "SireCAS/complexvalues.h"
#include "SireCAS/expression.h"
#include "SireCAS/symbol.h"
#include "SireCAS/symbolvalue.h"

using namespace SireCAS;

using boost::python::register_tuple;

void register_SireCAS_containers()
{
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    register_list<QList<Expression>>();
#endif
    register_list<QVector<Expression>>();

    register_list<QList<Factor>>();

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    register_list<QList<Symbol>>();
#endif
    register_list<QVector<Symbol>>();

    register_list<QList<SymbolValue>>();
    register_list<QList<SymbolComplex>>();
    register_list<QList<SymbolExpression>>();

    register_set<QSet<SymbolID>>();
    register_set<QSet<Symbol>>();

    register_set<Symbols>();

    register_dict<QHash<SymbolID, Complex>>();
    register_dict<QHash<SymbolID, Expression>>();
    register_dict<QHash<SymbolID, double>>();

    register_dict<QHash<Symbol, double>>();
    register_dict<QHash<Symbol, Complex>>();
    register_dict<QHash<Symbol, Expression>>();
}
