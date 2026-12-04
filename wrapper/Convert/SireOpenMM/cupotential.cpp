#include "cupotential.h"

#ifndef _WIN32
#include <dlfcn.h>
#include <unistd.h>
#endif

#include <mutex>
#include <string>

using namespace SireOpenMM;

namespace
{
    const char *LIBRARY_NAME = "libSireOpenMMNvidia.so";

    typedef const CuPotentialInterface *(*CuPotentialFunction)();
}

const CuPotentialInterface *SireOpenMM::loadCuPotential(std::string *error)
{
#ifdef _WIN32
    if (error)
        *error = "cuPotential isn't supported on Windows.";
    return nullptr;
#else
    static std::mutex mutex;
    static const CuPotentialInterface *cupotential = nullptr;

    std::lock_guard<std::mutex> lock(mutex);

    // Only a successful load is cached, so that a failed one can be retried.
    if (cupotential)
        return cupotential;

    std::string load_error;

    Dl_info info;
    if (dladdr(reinterpret_cast<void *>(&SireOpenMM::loadCuPotential), &info) == 0 or not info.dli_fname)
    {
        load_error = "Unable to locate the _SireOpenMM module.";
    }
    else
    {
        std::string path(info.dli_fname);
        path = path.substr(0, path.find_last_of('/') + 1) + LIBRARY_NAME;

        if (access(path.c_str(), F_OK) != 0)
        {
            load_error = "This version of Sire was built without cuPotential support. "
                         "Rebuild with SIRE_CUPOTENTIAL_DIR set.";
        }
        else if (void *handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL))
        {
            auto get = reinterpret_cast<CuPotentialFunction>(dlsym(handle, "sire_cupotential_interface"));

            if (get)
                cupotential = get();
            else
                load_error = "Unable to find the cuPotential entry point in " + path;
        }
        else
        {
            const char *e = dlerror();
            load_error = e ? e : "Unknown error loading " + path;
        }
    }

    if (not cupotential and error)
        *error = load_error;

    return cupotential;
#endif
}
