// The CUDA part of the GPU-resident QM force, loaded on demand by _SireOpenMM so
// that Sire doesn't depend on the NVIDIA driver.

#include "deviceqm.h"

#include "openmm/KernelFactory.h"
#include "openmm/KernelImpl.h"
#include "openmm/OpenMMException.h"
#include "openmm/common/ContextSelector.h"
#include "openmm/cuda/CudaArray.h"
#include "openmm/cuda/CudaContext.h"
#include "openmm/cuda/CudaPlatform.h"
#include "openmm/internal/ContextImpl.h"

#include <dlfcn.h>

#include <algorithm>

#include <map>
#include <string>
#include <vector>

using namespace SireOpenMM;

namespace
{
    const char *KERNEL_NAME = "SireCalcDeviceQMForce";

    const int NUM_WEIGHTS = 2;

    // Gather the QM positions (Angstrom) in QM order, the cell (Angstrom) and the lambda
    // weights, then add the scaled callback forces and energy back into OpenMM's buffers.
    // The gather sets 'changed' to 'generation' if any input differs from the last call,
    // comparing the QM positions before they are made whole.
    const char *KERNEL_SOURCE = R"(
__device__ void gatherValue(double *out, double value, int *changed, int generation)
{
    if (*out != value)
    {
        *changed = generation;
        *out = value;
    }
}

extern "C" __global__ void gatherQM(const POS4 *__restrict__ posq,
#ifdef USE_CORRECTION
                                    const POS4 *__restrict__ posqCorrection,
#endif
                                    const int *__restrict__ atomIndex,
                                    const int *__restrict__ qmIndex,
                                    const int *__restrict__ mmIndex,
                                    double *__restrict__ xyz,
                                    double *__restrict__ xyzRaw,
                                    double *__restrict__ xyzMM,
                                    double *__restrict__ cell,
                                    double *__restrict__ weights,
                                    int *__restrict__ changed,
                                    int numAtoms,
                                    double ax, double ay, double az,
                                    double bx, double by, double bz,
                                    double cx, double cy, double cz,
                                    double ml, double embed,
                                    int generation)
{
    if (blockIdx.x == 0 && threadIdx.x == 0)
    {
        const double box[9] = {ax, ay, az, bx, by, bz, cx, cy, cz};
        for (int k = 0; k < 9; k++)
            gatherValue(&cell[k], 10 * box[k], changed, generation);
        weights[0] = ml;
        weights[1] = embed;
    }

    for (int j = blockIdx.x * blockDim.x + threadIdx.x; j < numAtoms; j += blockDim.x * gridDim.x)
    {
        const int atom = atomIndex[j];
        const int slot = qmIndex[atom];
        const int mmSlot = mmIndex[atom];

        if (slot >= 0 || mmSlot >= 0)
        {
            const POS4 p = posq[j];
            double x = p.x, y = p.y, z = p.z;
#ifdef USE_CORRECTION
            const POS4 c = posqCorrection[j];
            x += c.x; y += c.y; z += c.z;
#endif
            const double value[3] = {10 * x, 10 * y, 10 * z};
            double *out = slot >= 0 ? &xyzRaw[3 * slot] : &xyzMM[3 * mmSlot];
            for (int k = 0; k < 3; k++)
                gatherValue(&out[k], value[k], changed, generation);
            if (slot >= 0)
            {
                xyz[3 * slot] = value[0];
                xyz[3 * slot + 1] = value[1];
                xyz[3 * slot + 2] = value[2];
            }
        }
    }
}

// Image the QM atoms about the first, since OpenMM wraps each molecule into the box separately.
// The box is OpenMM's reduced triclinic box, in Angstrom.
extern "C" __global__ void wholeQM(double *__restrict__ xyz, int numQM,
                                   double ax, double bx, double by,
                                   double cx, double cy, double cz)
{
    for (int i = blockIdx.x * blockDim.x + threadIdx.x + 1; i < numQM; i += blockDim.x * gridDim.x)
    {
        double dx = xyz[3 * i] - xyz[0];
        double dy = xyz[3 * i + 1] - xyz[1];
        double dz = xyz[3 * i + 2] - xyz[2];

        double s = round(dz / cz);
        dx -= s * cx; dy -= s * cy; dz -= s * cz;
        s = round(dy / by);
        dx -= s * bx; dy -= s * by;
        dx -= round(dx / ax) * ax;

        // The reduction above is only exact within half the box's perpendicular
        // width, so pick the nearest of the neighbouring images.
        double best[3] = {dx, dy, dz};
        double best_r2 = dx * dx + dy * dy + dz * dz;
        for (int k = -1; k <= 1; k++)
            for (int j = -1; j <= 1; j++)
                for (int l = -1; l <= 1; l++)
                {
                    double ex = dx + l * ax + j * bx + k * cx;
                    double ey = dy + j * by + k * cy;
                    double ez = dz + k * cz;
                    double r2 = ex * ex + ey * ey + ez * ez;
                    if (r2 < best_r2)
                    {
                        best[0] = ex; best[1] = ey; best[2] = ez;
                        best_r2 = r2;
                    }
                }

        xyz[3 * i] = xyz[0] + best[0];
        xyz[3 * i + 1] = xyz[1] + best[1];
        xyz[3 * i + 2] = xyz[2] + best[2];
    }
}

extern "C" __global__ void scatterQM(unsigned long long *__restrict__ forceBuffer,
                                     ENERGY *__restrict__ energyBuffer,
                                     const int *__restrict__ atomIndex,
                                     const int *__restrict__ qmIndex,
                                     const int *__restrict__ mmIndex,
                                     const double *__restrict__ forces,
                                     const double *__restrict__ forcesMM,
                                     const double *__restrict__ energy,
                                     int numAtoms,
                                     int paddedNumAtoms,
                                     double scale,
                                     int includeForces,
                                     int includeEnergy)
{
    if (includeEnergy && blockIdx.x == 0 && threadIdx.x == 0)
        atomicAdd(&energyBuffer[0], (ENERGY) (scale * energy[0]));

    if (!includeForces)
        return;

    for (int j = blockIdx.x * blockDim.x + threadIdx.x; j < numAtoms; j += blockDim.x * gridDim.x)
    {
        const int atom = atomIndex[j];
        const int slot = qmIndex[atom];
        const int mmSlot = mmIndex[atom];

        if (slot >= 0 || mmSlot >= 0)
        {
            const double *in = slot >= 0 ? &forces[3 * slot] : &forcesMM[3 * mmSlot];

            for (int k = 0; k < 3; k++)
            {
                const long long f = (long long) (scale * in[k] * 0x100000000);
                atomicAdd(&forceBuffer[j + k * paddedNumAtoms], (unsigned long long) f);
            }
        }
    }
}
)";

    // PyTorch uses the primary context, while OpenMM creates its own. The driver
    // is already loaded by OpenMM's CUDA platform, so look the functions up at runtime.
    void *driver_function(void *handle, const char *name)
    {
        return handle ? dlsym(handle, name) : nullptr;
    }

    struct Driver
    {
        CUresult (*retain)(CUcontext *, CUdevice);
        CUresult (*release)(CUdevice);
        CUresult (*push)(CUcontext);
        CUresult (*pop)(CUcontext *);
        CUresult (*stream_create)(CUstream *, unsigned int);
        CUresult (*stream_destroy)(CUstream);
        CUresult (*event_create)(CUevent *, unsigned int);
        CUresult (*event_destroy)(CUevent);
        CUresult (*event_record)(CUevent, CUstream);
        CUresult (*stream_wait_event)(CUstream, CUevent, unsigned int);
        CUresult (*stream_synchronize)(CUstream);
    };

    const Driver &driver()
    {
        static const Driver d = []()
        {
            void *h = dlopen("libcuda.so.1", RTLD_NOW | RTLD_NOLOAD);
            if (not h)
                h = dlopen("libcuda.so.1", RTLD_NOW);

            Driver d;
            d.retain = reinterpret_cast<decltype(d.retain)>(driver_function(h, "cuDevicePrimaryCtxRetain"));
            d.release = reinterpret_cast<decltype(d.release)>(driver_function(h, "cuDevicePrimaryCtxRelease_v2"));
            d.push = reinterpret_cast<decltype(d.push)>(driver_function(h, "cuCtxPushCurrent_v2"));
            d.pop = reinterpret_cast<decltype(d.pop)>(driver_function(h, "cuCtxPopCurrent_v2"));
            d.stream_create = reinterpret_cast<decltype(d.stream_create)>(driver_function(h, "cuStreamCreate"));
            d.stream_destroy = reinterpret_cast<decltype(d.stream_destroy)>(driver_function(h, "cuStreamDestroy_v2"));
            d.event_create = reinterpret_cast<decltype(d.event_create)>(driver_function(h, "cuEventCreate"));
            d.event_destroy = reinterpret_cast<decltype(d.event_destroy)>(driver_function(h, "cuEventDestroy_v2"));
            d.event_record = reinterpret_cast<decltype(d.event_record)>(driver_function(h, "cuEventRecord"));
            d.stream_wait_event = reinterpret_cast<decltype(d.stream_wait_event)>(driver_function(h, "cuStreamWaitEvent"));
            d.stream_synchronize = reinterpret_cast<decltype(d.stream_synchronize)>(driver_function(h, "cuStreamSynchronize"));

            if (not(d.retain and d.release and d.push and d.pop and d.stream_create and d.stream_destroy and
                    d.event_create and d.event_destroy and d.event_record and d.stream_wait_event and
                    d.stream_synchronize))
                throw OpenMM::OpenMMException("Unable to find the CUDA driver context functions.");

            return d;
        }();

        return d;
    }

    class DeviceQMKernel : public OpenMM::KernelImpl
    {
    public:
        DeviceQMKernel(const std::string &name, const OpenMM::Platform &platform, OpenMM::CudaContext &cu)
            : OpenMM::KernelImpl(name, platform), cu(cu)
        {
            const auto &d = driver();

            if (d.retain(&this->primary_context, cu.getDevice()) != CUDA_SUCCESS)
                throw OpenMM::OpenMMException("Unable to retain the primary CUDA context.");

            this->shared_context = cu.getContext() == this->primary_context;

            {
                OpenMM::ContextSelector selector(cu);
                d.event_create(&this->gathered, CU_EVENT_DISABLE_TIMING);
            }

            d.push(this->primary_context);
            d.stream_create(&this->torch_stream, CU_STREAM_NON_BLOCKING);
            d.event_create(&this->computed, CU_EVENT_DISABLE_TIMING);
            CUcontext ctx;
            d.pop(&ctx);
        }

        ~DeviceQMKernel()
        {
            const auto &d = driver();

            // A CUDA graph that was captured on the stream must go first.
            if (this->spec and this->spec->release)
                this->spec->release(reinterpret_cast<std::uintptr_t>(this->torch_stream));

            {
                OpenMM::ContextSelector selector(this->cu);
                d.event_destroy(this->gathered);
            }

            d.push(this->primary_context);
            d.stream_synchronize(this->torch_stream);
            d.event_destroy(this->computed);
            d.stream_destroy(this->torch_stream);
            CUcontext ctx;
            d.pop(&ctx);

            d.release(this->cu.getDevice());
        }

        void initialize(const OpenMM::System &system, const DeviceQMSpec &spec)
        {
            OpenMM::ContextSelector selector(this->cu);

            this->spec = &spec;
            this->is_periodic = system.usesPeriodicBoundaryConditions();

            const auto &atoms = spec.atoms;
            this->num_qm = atoms.size();

            std::vector<int> qm_index(system.getNumParticles(), -1);
            for (int i = 0; i < this->num_qm; ++i)
                qm_index[atoms[i]] = i;

            // Every other particle is an MM atom, when these are needed.
            std::vector<int> mm_index(system.getNumParticles(), -1);
            std::vector<double> charges_mm;
            std::vector<double> charges_mm1;
            if (spec.gather_mm)
            {
                const auto &charges = spec.charges;
                const auto &charges1 = spec.charges1.empty() ? spec.charges : spec.charges1;

                // Restraint anchor particles follow the atoms and have no charge.
                const int num_atoms = std::min<int>(system.getNumParticles(), charges.size());

                for (int i = 0; i < num_atoms; ++i)
                {
                    if (qm_index[i] < 0)
                    {
                        mm_index[i] = charges_mm.size();
                        charges_mm.push_back(charges[i]);
                        charges_mm1.push_back(charges1[i]);
                    }
                }
            }
            this->num_mm = charges_mm.size();

            this->qm_index.initialize<int>(this->cu, qm_index.size(), "sireQMIndex");
            this->qm_index.upload(qm_index);
            this->mm_index.initialize<int>(this->cu, mm_index.size(), "sireMMIndex");
            this->mm_index.upload(mm_index);

            const int mm_size = std::max(1, this->num_mm);
            this->xyz_mm.initialize<double>(this->cu, 3 * mm_size, "sireMMPositions");
            this->forces_mm.initialize<double>(this->cu, 3 * mm_size, "sireMMForces");
            this->forces_mm.upload(std::vector<double>(3 * mm_size, 0.0));
            charges_mm.resize(mm_size, 0.0);

            // An end-states engine has a row of MM charges for each end state.
            if (spec.is_end_states)
            {
                charges_mm1.resize(mm_size, 0.0);
                charges_mm.insert(charges_mm.end(), charges_mm1.begin(), charges_mm1.end());
            }

            this->charges_mm.initialize<double>(this->cu, charges_mm.size(), "sireMMCharges");
            this->charges_mm.upload(charges_mm);

            this->xyz.initialize<double>(this->cu, 3 * this->num_qm, "sireQMPositions");
            this->forces.initialize<double>(this->cu, 3 * this->num_qm, "sireQMForces");
            this->cell.initialize<double>(this->cu, 9, "sireQMCell");
            this->energy.initialize<double>(this->cu, 1, "sireQMEnergy");
            this->weights.initialize<double>(this->cu, NUM_WEIGHTS, "sireQMWeights");
            this->xyz_raw.initialize<double>(this->cu, 3 * this->num_qm, "sireQMRawPositions");
            this->changed.initialize<int>(this->cu, 1, "sireQMChanged");
            this->forces.upload(std::vector<double>(3 * this->num_qm, 0.0));
            this->energy.upload(std::vector<double>(1, 0.0));
            this->weights.upload(std::vector<double>(NUM_WEIGHTS, 0.0));
            this->xyz_raw.upload(std::vector<double>(3 * this->num_qm, 0.0));
            this->changed.upload(std::vector<int>(1, 0));

            this->use_correction = this->cu.getUseMixedPrecision();

            std::map<std::string, std::string> defines;
            defines["POS4"] = this->cu.getUseDoublePrecision() ? "double4" : "float4";
            defines["ENERGY"] = (this->cu.getUseDoublePrecision() or this->cu.getUseMixedPrecision()) ? "double" : "float";
            if (this->use_correction)
                defines["USE_CORRECTION"] = "1";

            CUmodule module = this->cu.createModule(KERNEL_SOURCE, defines);
            this->gather_kernel = this->cu.getKernel(module, "gatherQM");
            this->whole_kernel = this->cu.getKernel(module, "wholeQM");
            this->scatter_kernel = this->cu.getKernel(module, "scatterQM");
        }

        double execute(OpenMM::ContextImpl &context, const DeviceQMSpec &spec,
                       bool include_forces, bool include_energy)
        {
            OpenMM::ContextSelector selector(this->cu);

            int num_atoms = this->cu.getNumAtoms();
            int padded_num_atoms = this->cu.getPaddedNumAtoms();

            OpenMM::Vec3 a, b, c;
            this->cu.getPeriodicBoxVectors(a, b, c);
            double box[9] = {a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]};

            CUdeviceptr posq = this->cu.unwrap(this->cu.getPosq()).getDevicePointer();
            CUdeviceptr atom_index = this->cu.unwrap(this->cu.getAtomIndexArray()).getDevicePointer();
            CUdeviceptr qm_index = this->qm_index.getDevicePointer();
            CUdeviceptr mm_index = this->mm_index.getDevicePointer();
            CUdeviceptr xyz = this->xyz.getDevicePointer();
            CUdeviceptr xyz_mm = this->xyz_mm.getDevicePointer();
            CUdeviceptr charges_mm = this->charges_mm.getDevicePointer();
            CUdeviceptr forces_mm = this->forces_mm.getDevicePointer();
            CUdeviceptr cell = this->cell.getDevicePointer();
            CUdeviceptr forces = this->forces.getDevicePointer();
            CUdeviceptr energy = this->energy.getDevicePointer();
            CUdeviceptr weights = this->weights.getDevicePointer();
            CUdeviceptr xyz_raw = this->xyz_raw.getDevicePointer();
            CUdeviceptr changed = this->changed.getDevicePointer();

            int generation = ++this->generation;

            double ml = this->getLambda(context, spec);
            double embed = std::min(1.0, std::max(0.0, spec.embed_lambda()));
            double scale = spec.is_end_states ? 1.0 : ml;

            std::vector<void *> gather_args = {&posq};
            CUdeviceptr correction = 0;
            if (this->use_correction)
            {
                correction = this->cu.unwrap(this->cu.getPosqCorrection()).getDevicePointer();
                gather_args.push_back(&correction);
            }
            for (void *arg : {(void *)&atom_index, (void *)&qm_index, (void *)&mm_index, (void *)&xyz,
                              (void *)&xyz_raw, (void *)&xyz_mm, (void *)&cell, (void *)&weights,
                              (void *)&changed, (void *)&num_atoms})
                gather_args.push_back(arg);
            for (int i = 0; i < 9; ++i)
                gather_args.push_back(&box[i]);
            gather_args.push_back(&ml);
            gather_args.push_back(&embed);
            gather_args.push_back(&generation);

            this->cu.executeKernel(this->gather_kernel, gather_args.data(), num_atoms);

            // For an energy-only evaluation with unchanged inputs, e.g. at another lambda, the
            // callback can reuse its last energies rather than run the model.
            int reuse = 0;
            if (not include_forces and this->have_cache)
            {
                std::vector<int> flag;
                this->changed.download(flag);
                reuse = flag[0] != generation;
            }
            this->have_cache = false;

            if (this->is_periodic and this->num_qm > 1)
            {
                double ax = 10 * a[0], bx = 10 * b[0], by = 10 * b[1];
                double cx = 10 * c[0], cy = 10 * c[1], cz = 10 * c[2];
                void *whole_args[] = {&xyz, &this->num_qm, &ax, &bx, &by, &cx, &cy, &cz};
                this->cu.executeKernel(this->whole_kernel, whole_args, this->num_qm);
            }

            const auto &d = driver();
            d.event_record(this->gathered, this->cu.getCurrentStream());

            // Run the callback in the primary context used by PyTorch, on its own stream.
            d.push(this->primary_context);
            d.stream_wait_event(this->torch_stream, this->gathered, 0);

            try
            {
                // A null cell tells the callback that the system isn't periodic.
                spec.callback({xyz, xyz_mm, charges_mm, this->is_periodic ? cell : 0, forces, forces_mm,
                               energy, weights, this->num_qm, this->num_mm, NUM_WEIGHTS, reuse,
                               reinterpret_cast<std::uintptr_t>(this->torch_stream)});
                this->have_cache = true;
            }
            catch (...)
            {
                CUcontext ctx;
                d.pop(&ctx);
                throw;
            }

            // With separate contexts, waiting on events in both directions leaves work queued in
            // both contexts, which the GPU time-slices, so synchronise the host here instead.
            if (this->shared_context)
                d.event_record(this->computed, this->torch_stream);
            else
                d.stream_synchronize(this->torch_stream);
            CUcontext ctx;
            d.pop(&ctx);

            if (this->shared_context)
                d.stream_wait_event(this->cu.getCurrentStream(), this->computed, 0);

            int do_forces = include_forces;
            int do_energy = include_energy;

            CUdeviceptr force_buffer = this->cu.unwrap(this->cu.getLongForceBuffer()).getDevicePointer();
            CUdeviceptr energy_buffer = this->cu.unwrap(this->cu.getEnergyBuffer()).getDevicePointer();

            void *scatter_args[] = {&force_buffer, &energy_buffer, &atom_index, &qm_index, &mm_index, &forces,
                                    &forces_mm, &energy, &num_atoms, &padded_num_atoms, &scale, &do_forces,
                                    &do_energy};

            this->cu.executeKernel(this->scatter_kernel, scatter_args, num_atoms);

            // The energy is added to OpenMM's energy buffer on the device.
            return 0.0;
        }

    private:
        double getLambda(OpenMM::ContextImpl &context, const DeviceQMSpec &spec) const
        {
            double lambda;

            try
            {
                lambda = context.getParameter("lambda_emle");
            }
            catch (...)
            {
                try
                {
                    lambda = context.getParameter("lambda_interpolate");
                }
                catch (...)
                {
                    lambda = spec.lambda();
                }
            }

            return std::min(1.0, std::max(0.0, lambda));
        }

        OpenMM::CudaContext &cu;
        const DeviceQMSpec *spec = nullptr;
        bool is_periodic = true;
        bool shared_context = false;
        CUcontext primary_context;
        CUstream torch_stream;
        CUevent gathered;
        CUevent computed;
        OpenMM::CudaArray qm_index;
        OpenMM::CudaArray mm_index;
        OpenMM::CudaArray xyz;
        OpenMM::CudaArray xyz_mm;
        OpenMM::CudaArray charges_mm;
        OpenMM::CudaArray forces_mm;
        OpenMM::CudaArray forces;
        OpenMM::CudaArray cell;
        OpenMM::CudaArray energy;
        OpenMM::CudaArray weights;
        OpenMM::CudaArray xyz_raw;
        OpenMM::CudaArray changed;
        int generation = 0;
        bool have_cache = false;
        CUfunction gather_kernel;
        CUfunction whole_kernel;
        CUfunction scatter_kernel;
        int num_qm = 0;
        int num_mm = 0;
        bool use_correction = false;
    };

    class DeviceQMKernelFactory : public OpenMM::KernelFactory
    {
    public:
        OpenMM::KernelImpl *createKernelImpl(std::string name, const OpenMM::Platform &platform,
                                             OpenMM::ContextImpl &context) const
        {
            auto &data = *static_cast<OpenMM::CudaPlatform::PlatformData *>(context.getPlatformData());
            return new DeviceQMKernel(name, platform, *data.contexts[0]);
        }
    };

    class DeviceQMForceImpl : public OpenMM::ForceImpl
    {
    public:
        DeviceQMForceImpl(const DeviceQMSpec &spec) : spec(spec)
        {
        }

        void initialize(OpenMM::ContextImpl &context)
        {
            auto &platform = context.getPlatform();

            if (platform.getName() != "CUDA")
                throw OpenMM::OpenMMException(
                    "The device QM callback requires the CUDA platform.");

            this->kernel = context.getPlatform().createKernel(KERNEL_NAME, context);
            this->kernel.getAs<DeviceQMKernel>().initialize(context.getSystem(), this->spec);
        }

        const OpenMM::Force &getOwner() const
        {
            return *this->spec.owner;
        }

        void updateContextState(OpenMM::ContextImpl &context, bool &forcesInvalid)
        {
        }

        double calcForcesAndEnergy(OpenMM::ContextImpl &context, bool includeForces,
                                   bool includeEnergy, int groups)
        {
            if ((groups & (1 << this->spec.owner->getForceGroup())) == 0)
                return 0.0;

            return this->kernel.getAs<DeviceQMKernel>().execute(context, this->spec, includeForces, includeEnergy);
        }

        std::map<std::string, double> getDefaultParameters()
        {
            return {};
        }

        std::vector<std::string> getKernelNames()
        {
            return {KERNEL_NAME};
        }

    private:
        DeviceQMSpec spec;
        OpenMM::Kernel kernel;
    };
}

extern "C" __attribute__((visibility("default"))) OpenMM::ForceImpl *
sire_create_device_qm_force_impl(const DeviceQMSpec &spec)
{
    // The Context checks for the kernel before initialising the force, so register it now.
    auto &platform = OpenMM::Platform::getPlatformByName("CUDA");

    if (not platform.supportsKernels({KERNEL_NAME}))
        platform.registerKernelFactory(KERNEL_NAME, new DeviceQMKernelFactory());

    return new DeviceQMForceImpl(spec);
}
