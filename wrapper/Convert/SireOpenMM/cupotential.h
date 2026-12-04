#ifndef SIREOPENMM_CUPOTENTIAL_H
#define SIREOPENMM_CUPOTENTIAL_H

#include "openmm/Context.h"
#include "openmm/Force.h"
#include "openmm/NonbondedForce.h"

#include <string>

namespace SireOpenMM
{
    // The parts of cuPotential's NvOpenMM::NonbondedForce that Sire uses. It's implemented
    // by libSireOpenMMNvidia, which is only loaded when cuPotential is used.
    class CuPotentialInterface
    {
    public:
        virtual ~CuPotentialInterface()
        {
        }

        // A new NvOpenMM::NonbondedForce, converted from 'force'.
        virtual OpenMM::Force *convert(const OpenMM::NonbondedForce &force) const = 0;

        // The PME error tolerance that cuPotential requires.
        virtual double getErrorTolerance() const = 0;

        // Whether 'force' is an NvOpenMM::NonbondedForce.
        virtual bool isNonbondedForce(const OpenMM::Force &force) const = 0;

        virtual int getNumParticles(const OpenMM::Force &force) const = 0;

        virtual double getCutoffDistance(const OpenMM::Force &force) const = 0;

        virtual void getParticleParameters(const OpenMM::Force &force, int i, double &q,
                                           double &sig, double &eps) const = 0;

        virtual void setParticleParameters(OpenMM::Force &force, int i, double q,
                                           double sig, double eps) const = 0;

        virtual void getExceptionParameters(const OpenMM::Force &force, int i, int &a0, int &a1,
                                            double &qq, double &sig, double &eps) const = 0;

        virtual void setExceptionParameters(OpenMM::Force &force, int i, int a0, int a1,
                                            double qq, double sig, double eps) const = 0;

        virtual void updateParametersInContext(OpenMM::Force &force,
                                               OpenMM::Context &context) const = 0;
    };

    // Load libSireOpenMMNvidia from next to this module, or return nullptr, setting
    // 'error' if given.
    const CuPotentialInterface *loadCuPotential(std::string *error = nullptr);
}

#endif
