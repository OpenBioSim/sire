#ifndef SIREOPENMM_DEVICEQM_H
#define SIREOPENMM_DEVICEQM_H

#include "openmm/Force.h"
#include "openmm/internal/ForceImpl.h"

#include <cstdint>
#include <functional>
#include <vector>

// This header is shared with the separately built CUDA library, so it only
// depends on OpenMM.

namespace SireOpenMM
{
    class PyQMForce;

    //! Device pointers and sizes passed to a device QM callback. Positions are
    //! in Angstrom, forces in kJ/mol/nm and the energy in kJ/mol, all float64.
    struct DeviceQMPointers
    {
        std::uintptr_t xyz_qm;
        std::uintptr_t xyz_mm;
        std::uintptr_t charges_mm;
        std::uintptr_t cell;
        std::uintptr_t forces_qm;
        std::uintptr_t forces_mm;
        std::uintptr_t energy;
        //! The lambda weights (ml, embed) for the callback's energy channels.
        std::uintptr_t weights;
        int num_qm;
        int num_mm;
        int num_weights;
        //! Whether the inputs are unchanged since the last call and only the
        //! energy is needed, so the callback can reuse its last energies.
        int reuse;
        std::uintptr_t stream;
    };

    //! Everything the CUDA library needs to evaluate a device QM force.
    struct DeviceQMSpec
    {
        const OpenMM::Force *owner;

        //! The QM atom indices, in QM order.
        std::vector<int> atoms;

        //! The charge of every particle.
        std::vector<double> charges;

        //! The charge of every particle in the perturbed end state, or empty if
        //! the charges are the same as 'charges'.
        std::vector<double> charges1;

        //! Whether to gather the positions of the non-QM particles, which are
        //! needed for electrostatic embedding and for link atoms.
        bool gather_mm;

        //! Whether the callback applies the lambda weights itself, so the
        //! energy and forces are added unscaled.
        bool is_end_states;

        //! The lambda value stored on the force.
        std::function<double()> lambda;

        //! The embedding lambda value stored on the force.
        std::function<double()> embed_lambda;

        //! Run the callback, which must enqueue its work on the given stream.
        std::function<void(const DeviceQMPointers &)> callback;

        //! Release what the callback holds for the context using this stream,
        //! e.g. a CUDA graph, before the stream is destroyed.
        std::function<void(std::uintptr_t)> release;
    };

    //! The entry point exported by the CUDA library.
    typedef OpenMM::ForceImpl *(*CreateDeviceQMForceImplFunction)(const DeviceQMSpec &);

    //! Create a ForceImpl that evaluates the PyQMForce callback on
    //! device-resident data on the CUDA platform.
    OpenMM::ForceImpl *createDeviceQMForceImpl(const PyQMForce &owner);
}

#endif
