#include "cupotential.h"

#ifndef _WIN32
#include <dlfcn.h>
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
    static std::string load_error;

    std::lock_guard<std::mutex> lock(mutex);

    if (not cupotential and load_error.empty())
    {
        Dl_info info;
        if (dladdr(reinterpret_cast<void *>(&SireOpenMM::loadCuPotential), &info) == 0 or not info.dli_fname)
        {
            load_error = "Unable to locate the _SireOpenMM module.";
        }
        else
        {
            std::string path(info.dli_fname);
            path = path.substr(0, path.find_last_of('/') + 1) + LIBRARY_NAME;

            void *handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);

            if (not handle)
            {
                const char *e = dlerror();
                load_error = e ? e : "Unknown error loading " + path;
            }
            else
            {
                auto get = reinterpret_cast<CuPotentialFunction>(dlsym(handle, "sire_cupotential_interface"));

                if (get)
                    cupotential = get();
                else
                    load_error = "Unable to find the cuPotential entry point in " + path;
            }
        }
    }

    if (not cupotential and error)
        *error = load_error;

    return cupotential;
#endif
}
