// cuPotential support, loaded on demand by _SireOpenMM so that Sire doesn't depend on
// the cuPotential plugin.

#include "cupotential.h"

#include "nvopenmm/NonbondedForce.h"

using namespace SireOpenMM;

namespace
{
    const NvOpenMM::NonbondedForce &nv(const OpenMM::Force &force)
    {
        return dynamic_cast<const NvOpenMM::NonbondedForce &>(force);
    }

    NvOpenMM::NonbondedForce &nv(OpenMM::Force &force)
    {
        return dynamic_cast<NvOpenMM::NonbondedForce &>(force);
    }

    class CuPotential : public CuPotentialInterface
    {
    public:
        OpenMM::Force *convert(const OpenMM::NonbondedForce &force) const override
        {
            return new NvOpenMM::NonbondedForce(force, NvOpenMM::NonbondedForce::AutoBoxSafety,
                                                NvOpenMM::NonbondedForce::Prolate);
        }

        double getErrorTolerance() const override
        {
            return NvOpenMM::NonbondedForce::ForceErrorTolerance;
        }

        bool isNonbondedForce(const OpenMM::Force &force) const override
        {
            return dynamic_cast<const NvOpenMM::NonbondedForce *>(&force) != nullptr;
        }

        int getNumParticles(const OpenMM::Force &force) const override
        {
            return nv(force).getNumParticles();
        }

        double getCutoffDistance(const OpenMM::Force &force) const override
        {
            return nv(force).getCutoffDistance();
        }

        void getParticleParameters(const OpenMM::Force &force, int i, double &q,
                                   double &sig, double &eps) const override
        {
            nv(force).getParticleParameters(i, q, sig, eps);
        }

        void setParticleParameters(OpenMM::Force &force, int i, double q,
                                   double sig, double eps) const override
        {
            nv(force).setParticleParameters(i, q, sig, eps);
        }

        void getExceptionParameters(const OpenMM::Force &force, int i, int &a0, int &a1,
                                    double &qq, double &sig, double &eps) const override
        {
            nv(force).getExceptionParameters(i, a0, a1, qq, sig, eps);
        }

        void setExceptionParameters(OpenMM::Force &force, int i, int a0, int a1,
                                    double qq, double sig, double eps) const override
        {
            nv(force).setExceptionParameters(i, a0, a1, qq, sig, eps);
        }

        void updateParametersInContext(OpenMM::Force &force, OpenMM::Context &context) const override
        {
            nv(force).updateParametersInContext(context);
        }
    };
}

extern "C" __attribute__((visibility("default"))) const CuPotentialInterface *sire_cupotential_interface()
{
    static const CuPotential cupotential;
    return &cupotential;
}
