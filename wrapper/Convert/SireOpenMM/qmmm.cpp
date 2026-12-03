/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2023  Christopher Woods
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
  *  You can contact the authors via the website
  *  at https://sire.openbiosim.org
  *
\*********************************************/

#include "qmmm.h"

#include "SireError/errors.h"

using namespace SireBase;
using namespace SireOpenMM;

/////////
///////// Implementation of QMForce
/////////

/** Constructor */
QMForce::QMForce() : OpenMM::Force()
{
}

QMForce::~QMForce()
{
}

void QMForce::setReactionField(double cutoff, double dielectric)
{
    const double rc = 10.0 * cutoff;
    const double eps = dielectric;

    this->reaction_field.k = (eps - 1.0) / ((2.0 * eps + 1.0) * rc * rc * rc);
    this->reaction_field.c = (3.0 * eps) / ((2.0 * eps + 1.0) * rc);
    this->reaction_field.cutoff = rc;
}

void QMForce::setReactionField(const QMReactionField &reaction_field)
{
    this->reaction_field = reaction_field;
}

QMReactionField QMForce::getReactionField() const
{
    return this->reaction_field;
}

/////////
///////// Implementation of QMEngine
/////////

/** Constructor */
QMEngine::QMEngine() : Property()
{
}

/** Destructor */
QMEngine::~QMEngine()
{
}

/** Return a null QM engine */
const NullQMEngine &QMEngine::null()
{
    return *(create_shared_null<NullQMEngine>());
}

/////////
///////// Implementation of NullQMEngine
/////////

/** Constructor */
NullQMEngine::NullQMEngine() : ConcreteProperty<NullQMEngine, QMEngine>()
{
}

/** Destructor */
NullQMEngine::~NullQMEngine()
{
}

/** Return the type name */
const char *NullQMEngine::typeName()
{
    return QMetaType::typeName(qMetaTypeId<NullQMEngine>());
}

/** Return the type name */
const char *NullQMEngine::what() const
{
    return NullQMEngine::typeName();
}

/** Create a QM force object */
QMForce *NullQMEngine::createForce() const
{
    throw SireError::invalid_operation(QObject::tr("NullQMEngine::createForce() called"), CODELOC);
}
