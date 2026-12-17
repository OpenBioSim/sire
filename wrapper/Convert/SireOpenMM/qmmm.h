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

#ifndef SIREOPENMM_QMMM_H
#define SIREOPENMM_QMMM_H

#include "OpenMM.h"
#include "openmm/Force.h"

#include <QVector>

#include "sireglobal.h"

#include "SireBase/property.h"

SIRE_BEGIN_HEADER

namespace SireOpenMM
{
    class QMForce;
    class QMEngine;
    class NullQMEngine;

    //! The reaction field of the MM force, in Angstrom. A zero cutoff means
    //! plain Coulomb, e.g. for PME.
    struct QMReactionField
    {
        double k = 0.0;
        double c = 0.0;
        double cutoff = 0.0;
    };

    class QMForce : public OpenMM::Force
    {
    public:
        QMForce();

        virtual ~QMForce();

        //! Use the reaction field of the MM force, with this cutoff (nm) and
        //! dielectric, for the Coulomb interactions replaced by the embedding.
        void setReactionField(double cutoff, double dielectric);

        //! Set the reaction field of the MM force directly, e.g. when deserialising.
        void setReactionField(const QMReactionField &reaction_field);

        //! Get the reaction field of the MM force.
        QMReactionField getReactionField() const;

        //! Set the lambda weighting factor.
        virtual void setLambda(double lambda) = 0;

        //! Set the lambda weighting factor for the embedding energy. This is
        //! ignored by forces that can't separate the embedding energy.
        virtual void setEmbedLambda(double lambda)
        {
        }

        //! Get whether the force interpolates between the ML energies of two
        //! end states, rather than between MM and ML.
        virtual bool getIsEndStates() const
        {
            return false;
        }

        //! Get the indices of the QM atoms.
        virtual QVector<int> getAtoms() const = 0;

        //! Leave periodicity to the other forces, so OpenMM can query it.
        bool usesPeriodicBoundaryConditions() const override
        {
            return false;
        }

    protected:
        virtual OpenMM::ForceImpl *createImpl() const = 0;

    private:
        QMReactionField reaction_field;
    };

    class QMEngine : public SireBase::Property
    {
    public:
        QMEngine();

        virtual ~QMEngine();

        //! Clone the QM engine.
        virtual QMEngine *clone() const = 0;

        static const char *typeName()
        {
            return "SireOpenMM::QMEngine";
        }

        //! Create a QM force object.
        virtual QMForce *createForce() const = 0;

        //! Get the indices of the QM atoms.
        virtual QVector<int> getAtoms() const
        {
            return QVector<int>();
        }

        //! Get whether the engine interpolates between the ML energies of two
        //! end states, rather than between MM and ML.
        virtual bool getIsEndStates() const
        {
            return false;
        }

        //! Get a null QM engine.
        static const NullQMEngine &null();
    };

    typedef SireBase::PropPtr<SireOpenMM::QMEngine> QMEnginePtr;

    class NullQMEngine : public SireBase::ConcreteProperty<NullQMEngine, QMEngine>
    {
    public:
        NullQMEngine();

        ~NullQMEngine();

        //! Get the name of the QM engine.
        static const char *typeName();

        //! Get the name of the QM engine.
        const char *what() const;

        //! Create a QM force object.
        QMForce *createForce() const;
    };
}

SIRE_DECLARE_METATYPE(SireOpenMM::NullQMEngine)

SIRE_EXPOSE_CLASS(SireOpenMM::QMForce)
SIRE_EXPOSE_CLASS(SireOpenMM::QMEngine)
SIRE_EXPOSE_CLASS(SireOpenMM::NullQMEngine)

SIRE_EXPOSE_PROPERTY(SireOpenMM::QMEnginePtr, SireOpenMM::QMEngine)

SIRE_END_HEADER

#endif
