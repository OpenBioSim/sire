#include "deviceqm.h"
#include "pyqm.h"

#include "SireError/errors.h"

#include "openmm/OpenMMException.h"

#ifndef _WIN32
#include <dlfcn.h>
#endif

#include <mutex>
#include <string>

using namespace SireOpenMM;

namespace
{
    const char *LIBRARY_NAME = "libSireOpenMMCUDA.so";

    // Load the CUDA library from the directory containing this module. It's
    // only built on Linux.
    CreateDeviceQMForceImplFunction loadCreateFunction()
    {
#ifdef _WIN32
        return nullptr;
#else
        static std::mutex mutex;
        static CreateDeviceQMForceImplFunction create = nullptr;
        static std::string error;

        std::lock_guard<std::mutex> lock(mutex);

        if (create or not error.empty())
            return create;

        Dl_info info;
        if (dladdr(reinterpret_cast<void *>(&loadCreateFunction), &info) == 0 or not info.dli_fname)
        {
            error = "Unable to locate the _SireOpenMM module.";
            return nullptr;
        }

        std::string path(info.dli_fname);
        path = path.substr(0, path.find_last_of('/') + 1) + LIBRARY_NAME;

        void *handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);

        if (not handle)
        {
            const char *e = dlerror();
            error = e ? e : "Unknown error loading " + path;
            return nullptr;
        }

        create = reinterpret_cast<CreateDeviceQMForceImplFunction>(
            dlsym(handle, "sire_create_device_qm_force_impl"));

        if (not create)
            error = "Unable to find the device QM entry point in " + path;

        return create;
#endif
    }
}

OpenMM::ForceImpl *SireOpenMM::createDeviceQMForceImpl(const PyQMForce &owner)
{
    auto create = loadCreateFunction();

    if (not create)
        throw SireError::unsupported(QObject::tr(
                                         "The device QM callback requires a Linux version of Sire built "
                                         "with the OpenMM CUDA platform, and an NVIDIA driver."),
                                     CODELOC);

    DeviceQMSpec spec;
    spec.owner = &owner;

    for (const auto &atom : owner.getAtoms())
        spec.atoms.push_back(atom);

    for (const auto &charge : owner.getCharges())
        spec.charges.push_back(charge);

    const auto charges1 = owner.getCharges1();

    if (not charges1.isEmpty() and charges1.count() != owner.getCharges().count())
        throw SireError::incompatible_error(QObject::tr(
                                                "The QM engine has %1 charges for the perturbed end state, "
                                                "but %2 for the reference state.")
                                                .arg(charges1.count())
                                                .arg(owner.getCharges().count()),
                                            CODELOC);

    for (const auto &charge : charges1)
        spec.charges1.push_back(charge);

    spec.gather_mm = not owner.getIsMechanical() or not owner.getLinkAtoms().get<0>().isEmpty();

    spec.is_end_states = owner.getIsEndStates();

    spec.lambda = [&owner]()
    {
        return owner.getLambda();
    };

    spec.embed_lambda = [&owner]()
    {
        return owner.getEmbedLambda();
    };

    spec.callback = [&owner](const DeviceQMPointers &p)
    {
        owner.callDevice(p);
    };

    spec.release = [&owner](std::uintptr_t stream)
    {
        owner.releaseDevice(stream);
    };

    try
    {
        return create(spec);
    }
    catch (const OpenMM::OpenMMException &e)
    {
        throw SireError::unsupported(QObject::tr(
                                         "Unable to create the device QM force: %1")
                                         .arg(e.what()),
                                     CODELOC);
    }
}
