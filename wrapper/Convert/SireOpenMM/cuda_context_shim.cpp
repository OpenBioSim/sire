// Make OpenMM's CUDA platform use the device's primary context, which PyTorch
// and other libraries use, instead of creating its own. This saves memory per
// Context and avoids switching contexts on the GPU. It must be loaded with
// global symbol scope before OpenMM loads its CUDA plugin, e.g. via LD_PRELOAD
// or SIRE_SHARED_CUDA_CONTEXT. Contexts then share CUDA error state and the
// primary context's flags.

#include <cuda.h>
#include <dlfcn.h>

#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <vector>

#define SIRE_SHIM_EXPORT extern "C" __attribute__((visibility("default")))

namespace
{
    std::mutex mutex;
    std::vector<std::pair<CUcontext, CUdevice>> tracked;
    int num_created = 0;

    void *real(const char *name)
    {
        static void *libcuda = dlopen("libcuda.so.1", RTLD_NOW | RTLD_LOCAL);
        void *f = libcuda ? dlsym(libcuda, name) : nullptr;

        if (not f)
        {
            std::fprintf(stderr, "Sire CUDA context shim: unable to find %s\n", name);
            std::abort();
        }

        return f;
    }

    CUresult retain_primary(CUcontext *pctx, unsigned int flags, CUdevice dev)
    {
        auto set_flags = reinterpret_cast<CUresult (*)(CUdevice, unsigned int)>(
            real("cuDevicePrimaryCtxSetFlags_v2"));
        auto retain = reinterpret_cast<CUresult (*)(CUcontext *, CUdevice)>(
            real("cuDevicePrimaryCtxRetain"));
        auto push = reinterpret_cast<CUresult (*)(CUcontext)>(real("cuCtxPushCurrent_v2"));

        // This only succeeds if nothing has activated the primary context yet.
        set_flags(dev, flags & ~CU_CTX_MAP_HOST);

        CUresult result = retain(pctx, dev);

        if (result != CUDA_SUCCESS)
            return result;

        // cuCtxCreate makes the new context current.
        result = push(*pctx);

        std::lock_guard<std::mutex> lock(mutex);
        tracked.emplace_back(*pctx, dev);
        num_created++;

        return result;
    }
}

SIRE_SHIM_EXPORT CUresult cuCtxCreate_v2(CUcontext *pctx, unsigned int flags, CUdevice dev)
{
    return retain_primary(pctx, flags, dev);
}

#if CUDA_VERSION >= 12050
SIRE_SHIM_EXPORT CUresult cuCtxCreate_v4(CUcontext *pctx, CUctxCreateParams *, unsigned int flags, CUdevice dev)
{
    return retain_primary(pctx, flags, dev);
}
#endif

SIRE_SHIM_EXPORT CUresult cuCtxDestroy_v2(CUcontext ctx)
{
    {
        std::lock_guard<std::mutex> lock(mutex);

        for (auto it = tracked.begin(); it != tracked.end(); ++it)
        {
            if (it->first == ctx)
            {
                const CUdevice dev = it->second;
                tracked.erase(it);
                auto release = reinterpret_cast<CUresult (*)(CUdevice)>(real("cuDevicePrimaryCtxRelease_v2"));
                return release(dev);
            }
        }
    }

    auto destroy = reinterpret_cast<CUresult (*)(CUcontext)>(real("cuCtxDestroy_v2"));
    return destroy(ctx);
}

//! The number of contexts redirected to the primary context.
SIRE_SHIM_EXPORT int sire_cuda_context_shim_count()
{
    std::lock_guard<std::mutex> lock(mutex);
    return num_created;
}
