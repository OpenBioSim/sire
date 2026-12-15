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

#include <algorithm>
#include <limits>
#include <mutex>

#include <QHash>
#include <QIODevice>
#include <QUuid>

#include "openmm/serialization/SerializationNode.h"
#include "openmm/serialization/SerializationProxy.h"

#include "Helpers/scoped_gil_acquire.hpp"
#include "SireError/errors.h"

#include "SireMaths/vector.h"
#include "SireStream/datastream.h"
#include "SireStream/shareddatastream.h"
#include "SireVol/cartesian.h"
#include "SireVol/triclinicbox.h"

#include "deviceqm.h"
#include "pyqm.h"
#include "qmbox.h"
#include "qmselection.h"

using namespace SireMaths;
using namespace SireOpenMM;
using namespace SireStream;
using namespace SireVol;

// The delta used to place virtual point charges either side of the MM2
// atoms, in Angstrom.
static const double VIRTUAL_PC_DELTA = 0.01;

/////////
///////// Implementation of PyQMCallback
/////////

// The Python callback objects of streamed callbacks, by UUID. The GIL is taken
// before the mutex, since copying or releasing an object needs it.
static QHash<QString, bp::object> py_object_registry;
static std::mutex py_object_mutex;
static bool py_object_registry_closed = false;
static bool py_object_registry_atexit = false;

// Release the registry at Python exit, since its objects can't be released
// after the interpreter has shut down.
static void clearPyObjects()
{
    QHash<QString, bp::object> objects;

    {
        std::lock_guard<std::mutex> lock(py_object_mutex);
        objects.swap(py_object_registry);
        py_object_registry_closed = true;
    }
}

static void setPyObject(const bp::object &cb, const QString &uuid)
{
    SireHelpers::ScopedGILAcquire gil;
    std::lock_guard<std::mutex> lock(py_object_mutex);

    if (py_object_registry_closed)
    {
        return;
    }

    if (not py_object_registry_atexit)
    {
        bp::import("atexit").attr("register")(bp::make_function(&clearPyObjects));
        py_object_registry_atexit = true;
    }

    py_object_registry[uuid] = cb;
}

static void getPyObject(const QString &uuid, bp::object &cb)
{
    SireHelpers::ScopedGILAcquire gil;
    std::lock_guard<std::mutex> lock(py_object_mutex);

    if (not py_object_registry.contains(uuid))
    {
        throw SireError::invalid_key(QObject::tr(
                                         "Unable to find UUID %1 in the PyQMForce callback registry.")
                                         .arg(uuid),
                                     CODELOC);
    }

    cb = py_object_registry.value(uuid);
}

static const RegisterMetaType<PyQMCallback> r_pyqmcallback(NO_ROOT);

QDataStream &operator<<(QDataStream &ds, const PyQMCallback &pyqmcallback)
{
    writeHeader(ds, r_pyqmcallback, 1);

    SharedDataStream sds(ds);

    sds << pyqmcallback.uuid << pyqmcallback.name << pyqmcallback.is_method;

    setPyObject(pyqmcallback.py_object, pyqmcallback.uuid);

    return ds;
}

QDataStream &operator>>(QDataStream &ds, PyQMCallback &pyqmcallback)
{
    VersionID v = readHeader(ds, r_pyqmcallback);

    if (v == 1)
    {
        SharedDataStream sds(ds);

        // Get the UUID of the Python object and the callback name.
        sds >> pyqmcallback.uuid >> pyqmcallback.name >> pyqmcallback.is_method;

        // Set the Python object.
        getPyObject(pyqmcallback.uuid, pyqmcallback.py_object);
    }
    else
        throw version_error(v, "1", r_pyqmcallback, CODELOC);

    return ds;
}

PyQMCallback::PyQMCallback() : uuid(QUuid::createUuid().toString())
{
}

PyQMCallback::PyQMCallback(bp::object py_object, QString name)
    : py_object(py_object), name(name), uuid(QUuid::createUuid().toString())
{
    // Is this a method or free function.
    if (name.isEmpty())
    {
        this->is_method = false;
    }
}

boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>>
PyQMCallback::call(
    QVector<int> numbers_qm,
    QVector<double> charges_mm,
    QVector<QVector<double>> xyz_qm,
    QVector<QVector<double>> xyz_mm,
    QVector<QVector<double>> cell,
    QVector<int> idx_mm) const
{

    // Acquire GIL before calling Python code.
    SireHelpers::ScopedGILAcquire gil;

    // Pass None for the cell of a non-periodic system.
    const bp::object cell_obj = cell.isEmpty() ? bp::object() : bp::object(cell);

    if (this->is_method)
    {
        try
        {
            return bp::call_method<boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>>>(
                this->py_object.ptr(),
                this->name.toStdString().c_str(),
                numbers_qm,
                charges_mm,
                xyz_qm,
                xyz_mm,
                cell_obj,
                idx_mm);
        }
        catch (const bp::error_already_set &)
        {
            PyErr_Print();
            throw SireError::process_error(QObject::tr(
                                               "An error occurred when calling the QM Python callback method"),
                                           CODELOC);
        }
    }
    else
    {
        try
        {
            return bp::call<boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>>>(
                this->py_object.ptr(),
                numbers_qm,
                charges_mm,
                xyz_qm,
                xyz_mm,
                cell_obj,
                idx_mm);
        }
        catch (const bp::error_already_set &)
        {
            PyErr_Print();
            throw SireError::process_error(QObject::tr(
                                               "An error occurred when calling the QM Python callback method"),
                                           CODELOC);
        }
    }
}

boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>, QVector<double>>
PyQMCallback::call4(
    QVector<int> numbers_qm,
    QVector<double> charges_mm,
    QVector<QVector<double>> xyz_qm,
    QVector<QVector<double>> xyz_mm,
    QVector<QVector<double>> cell,
    QVector<int> idx_mm) const
{
    // Acquire GIL before calling Python code.
    SireHelpers::ScopedGILAcquire gil;

    // Pass None for the cell of a non-periodic system.
    const bp::object cell_obj = cell.isEmpty() ? bp::object() : bp::object(cell);

    bp::object result;
    try
    {
        if (this->is_method)
        {
            result = bp::call_method<bp::object>(
                this->py_object.ptr(),
                this->name.toStdString().c_str(),
                numbers_qm, charges_mm, xyz_qm, xyz_mm, cell_obj, idx_mm);
        }
        else
        {
            result = bp::call<bp::object>(
                this->py_object.ptr(),
                numbers_qm, charges_mm, xyz_qm, xyz_mm, cell_obj, idx_mm);
        }
    }
    catch (const bp::error_already_set &)
    {
        PyErr_Print();
        throw SireError::process_error(QObject::tr(
                                           "An error occurred when calling the QM Python callback method"),
                                       CODELOC);
    }

    // Extract mandatory first three elements while GIL is held.
    const auto energy = bp::extract<double>(result[0])();
    const auto forces_qm = bp::extract<QVector<QVector<double>>>(result[1])();
    const auto forces_mm = bp::extract<QVector<QVector<double>>>(result[2])();

    // Extract optional fourth element: dE/dcharges_mm (empty if not returned).
    QVector<double> dE_dcharges_mm;
    if (bp::len(result) > 3)
    {
        try
        {
            dE_dcharges_mm = bp::extract<QVector<double>>(result[3])();
        }
        catch (...)
        {
        }
    }

    return boost::make_tuple(energy, forces_qm, forces_mm, dE_dcharges_mm);
}

void PyQMCallback::callDevice(
    quintptr xyz_qm,
    quintptr xyz_mm,
    quintptr charges_mm,
    quintptr cell,
    quintptr forces_qm,
    quintptr forces_mm,
    quintptr energy,
    quintptr weights,
    int num_qm,
    int num_mm,
    int num_weights,
    double rf_k,
    double rf_c,
    double rf_cutoff,
    int reuse,
    quintptr stream) const
{
    // Acquire GIL before calling Python code.
    SireHelpers::ScopedGILAcquire gil;

    try
    {
        // A tuple keeps the number of arguments within Boost.Python's limit.
        const auto reaction_field = bp::make_tuple(rf_k, rf_c, rf_cutoff);

        if (this->is_method)
            bp::call_method<void>(this->py_object.ptr(), this->name.toStdString().c_str(),
                                  xyz_qm, xyz_mm, charges_mm, cell, forces_qm, forces_mm, energy,
                                  weights, num_qm, num_mm, num_weights, reaction_field, reuse, stream);
        else
            bp::call<void>(this->py_object.ptr(), xyz_qm, xyz_mm, charges_mm, cell, forces_qm, forces_mm,
                           energy, weights, num_qm, num_mm, num_weights, reaction_field, reuse, stream);
    }
    catch (const bp::error_already_set &)
    {
        PyErr_Print();
        throw SireError::process_error(QObject::tr(
                                           "An error occurred when calling the device QM Python callback"),
                                       CODELOC);
    }
}

void PyQMCallback::releaseDevice(quintptr stream) const
{
    SireHelpers::ScopedGILAcquire gil;

    try
    {
        if (PyObject_HasAttrString(this->py_object.ptr(), "release"))
            bp::call_method<void>(this->py_object.ptr(), "release", stream);
    }
    catch (const bp::error_already_set &)
    {
        PyErr_Print();
    }
}

const char *PyQMCallback::typeName()
{
    return QMetaType::typeName(qMetaTypeId<PyQMCallback>());
}

const char *PyQMCallback::what() const
{
    return PyQMCallback::typeName();
}

/////////
///////// Implementation of PyQMForce
/////////

static const RegisterMetaType<PyQMForce> r_pyqmforce(NO_ROOT);

QDataStream &operator<<(QDataStream &ds, const PyQMForce &pyqmforce)
{
    writeHeader(ds, r_pyqmforce, 3);

    SharedDataStream sds(ds);

    sds << pyqmforce.callback << pyqmforce.cutoff << pyqmforce.neighbour_list_frequency
        << pyqmforce.is_mechanical << pyqmforce.lambda << pyqmforce.atoms
        << pyqmforce.mm1_to_qm << pyqmforce.mm1_to_mm2 << pyqmforce.bond_scale_factors
        << pyqmforce.mm2_atoms << pyqmforce.numbers << pyqmforce.charges
        << pyqmforce.switch_width << pyqmforce.use_switch << pyqmforce.is_gpu_resident
        << pyqmforce.embed_lambda << pyqmforce.is_end_states << pyqmforce.charges1
        << pyqmforce.coulomb_qm_atoms << pyqmforce.coulomb_mm_atoms << pyqmforce.coulomb_scales;

    return ds;
}

QDataStream &operator>>(QDataStream &ds, PyQMForce &pyqmforce)
{
    VersionID v = readHeader(ds, r_pyqmforce);

    if (v == 3)
    {
        SharedDataStream sds(ds);

        sds >> pyqmforce.callback >> pyqmforce.cutoff >> pyqmforce.neighbour_list_frequency >> pyqmforce.is_mechanical >> pyqmforce.lambda >> pyqmforce.atoms >> pyqmforce.mm1_to_qm >> pyqmforce.mm1_to_mm2 >> pyqmforce.bond_scale_factors >> pyqmforce.mm2_atoms >> pyqmforce.numbers >> pyqmforce.charges >> pyqmforce.switch_width >> pyqmforce.use_switch >> pyqmforce.is_gpu_resident >> pyqmforce.embed_lambda >> pyqmforce.is_end_states >> pyqmforce.charges1 >> pyqmforce.coulomb_qm_atoms >> pyqmforce.coulomb_mm_atoms >> pyqmforce.coulomb_scales;
    }
    else if (v == 2)
    {
        SharedDataStream sds(ds);

        sds >> pyqmforce.callback >> pyqmforce.cutoff >> pyqmforce.neighbour_list_frequency >> pyqmforce.is_mechanical >> pyqmforce.lambda >> pyqmforce.atoms >> pyqmforce.mm1_to_qm >> pyqmforce.mm1_to_mm2 >> pyqmforce.bond_scale_factors >> pyqmforce.mm2_atoms >> pyqmforce.numbers >> pyqmforce.charges >> pyqmforce.switch_width >> pyqmforce.use_switch;

        pyqmforce.is_gpu_resident = false;
        pyqmforce.embed_lambda = pyqmforce.lambda;
        pyqmforce.is_end_states = false;
        pyqmforce.charges1.clear();
        pyqmforce.coulomb_qm_atoms.clear();
        pyqmforce.coulomb_mm_atoms.clear();
        pyqmforce.coulomb_scales.clear();
    }
    else if (v == 1)
    {
        SharedDataStream sds(ds);

        sds >> pyqmforce.callback >> pyqmforce.cutoff >> pyqmforce.neighbour_list_frequency >> pyqmforce.is_mechanical >> pyqmforce.lambda >> pyqmforce.atoms >> pyqmforce.mm1_to_qm >> pyqmforce.mm1_to_mm2 >> pyqmforce.bond_scale_factors >> pyqmforce.mm2_atoms >> pyqmforce.numbers >> pyqmforce.charges;

        pyqmforce.switch_width = 0.2;
        pyqmforce.use_switch = true;
        pyqmforce.is_gpu_resident = false;
        pyqmforce.embed_lambda = pyqmforce.lambda;
        pyqmforce.is_end_states = false;
        pyqmforce.charges1.clear();
        pyqmforce.coulomb_qm_atoms.clear();
        pyqmforce.coulomb_mm_atoms.clear();
        pyqmforce.coulomb_scales.clear();
    }
    else
        throw version_error(v, "1, 2, 3", r_pyqmforce, CODELOC);

    return ds;
}

PyQMForce::PyQMForce()
{
}

PyQMForce::PyQMForce(
    PyQMCallback callback,
    SireUnits::Dimension::Length cutoff,
    int neighbour_list_frequency,
    bool is_mechanical,
    double lambda,
    QVector<int> atoms,
    QMap<int, int> mm1_to_qm,
    QMap<int, QVector<int>> mm1_to_mm2,
    QMap<int, double> bond_scale_factors,
    QVector<int> mm2_atoms,
    QVector<int> numbers,
    QVector<double> charges,
    double switch_width,
    bool use_switch) : callback(callback),
                       cutoff(cutoff),
                       neighbour_list_frequency(neighbour_list_frequency),
                       is_mechanical(is_mechanical),
                       lambda(lambda),
                       atoms(atoms),
                       mm1_to_qm(mm1_to_qm),
                       mm1_to_mm2(mm1_to_mm2),
                       bond_scale_factors(bond_scale_factors),
                       mm2_atoms(mm2_atoms),
                       numbers(numbers),
                       charges(charges),
                       switch_width(switch_width),
                       use_switch(use_switch),
                       embed_lambda(lambda)
{
}

PyQMForce::PyQMForce(const PyQMForce &other) : QMForce(other),
                                               callback(other.callback),
                                               cutoff(other.cutoff),
                                               neighbour_list_frequency(other.neighbour_list_frequency),
                                               is_mechanical(other.is_mechanical),
                                               lambda(other.lambda),
                                               atoms(other.atoms),
                                               mm1_to_qm(other.mm1_to_qm),
                                               mm1_to_mm2(other.mm1_to_mm2),
                                               mm2_atoms(other.mm2_atoms),
                                               bond_scale_factors(other.bond_scale_factors),
                                               numbers(other.numbers),
                                               charges(other.charges),
                                               switch_width(other.switch_width),
                                               use_switch(other.use_switch),
                                               is_gpu_resident(other.is_gpu_resident),
                                               embed_lambda(other.embed_lambda),
                                               is_end_states(other.is_end_states),
                                               charges1(other.charges1),
                                               coulomb_qm_atoms(other.coulomb_qm_atoms),
                                               coulomb_mm_atoms(other.coulomb_mm_atoms),
                                               coulomb_scales(other.coulomb_scales)
{
}

PyQMForce &PyQMForce::operator=(const PyQMForce &other)
{
    QMForce::operator=(other);
    this->callback = other.callback;
    this->cutoff = other.cutoff;
    this->neighbour_list_frequency = other.neighbour_list_frequency;
    this->is_mechanical = other.is_mechanical;
    this->lambda = other.lambda;
    this->atoms = other.atoms;
    this->mm1_to_qm = other.mm1_to_qm;
    this->mm1_to_mm2 = other.mm1_to_mm2;
    this->mm2_atoms = other.mm2_atoms;
    this->bond_scale_factors = other.bond_scale_factors;
    this->numbers = other.numbers;
    this->charges = other.charges;
    this->switch_width = other.switch_width;
    this->use_switch = other.use_switch;
    this->is_gpu_resident = other.is_gpu_resident;
    this->embed_lambda = other.embed_lambda;
    this->is_end_states = other.is_end_states;
    this->charges1 = other.charges1;
    this->coulomb_qm_atoms = other.coulomb_qm_atoms;
    this->coulomb_mm_atoms = other.coulomb_mm_atoms;
    this->coulomb_scales = other.coulomb_scales;
    return *this;
}

void PyQMForce::setCallback(PyQMCallback callback)
{
    this->callback = callback;
}

PyQMCallback PyQMForce::getCallback() const
{
    return this->callback;
}

void PyQMForce::setLambda(double lambda)
{
    // Clamp the lambda value.
    if (lambda < 0.0)
    {
        lambda = 0.0;
    }
    else if (lambda > 1.0)
    {
        lambda = 1.0;
    }
    this->lambda = lambda;
}

double PyQMForce::getLambda() const
{
    return this->lambda;
}

void PyQMForce::setEmbedLambda(double lambda)
{
    this->embed_lambda = std::max(0.0, std::min(1.0, lambda));
}

double PyQMForce::getEmbedLambda() const
{
    return this->embed_lambda;
}

SireUnits::Dimension::Length PyQMForce::getCutoff() const
{
    return this->cutoff;
}

int PyQMForce::getNeighbourListFrequency() const
{
    return this->neighbour_list_frequency;
}

bool PyQMForce::getIsMechanical() const
{
    return this->is_mechanical;
    ;
}

bool PyQMForce::getIsGpuResident() const
{
    return this->is_gpu_resident;
}

void PyQMForce::setIsGpuResident(bool is_gpu_resident)
{
    this->is_gpu_resident = is_gpu_resident;
}

bool PyQMForce::getIsEndStates() const
{
    return this->is_end_states;
}

void PyQMForce::setIsEndStates(bool is_end_states)
{
    this->is_end_states = is_end_states;
}

void PyQMForce::releaseDevice(quintptr stream) const
{
    if (not Py_IsInitialized())
        return;

    SireHelpers::ScopedGILAcquire gil;

    this->callback.releaseDevice(stream);
}

void PyQMForce::callDevice(const DeviceQMPointers &p) const
{
    // The callback holds a Python object, so take the GIL before using it.
    SireHelpers::ScopedGILAcquire gil;

    const auto rf = this->getReactionField();

    this->callback.callDevice(p.xyz_qm, p.xyz_mm, p.charges_mm, p.cell, p.forces_qm, p.forces_mm,
                              p.energy, p.weights, p.num_qm, p.num_mm, p.num_weights,
                              rf.k, rf.c, rf.cutoff, p.reuse, p.stream);
}

QVector<int> PyQMForce::getAtoms() const
{
    return this->atoms;
}

boost::tuple<QVector<int>, QVector<int>, QVector<double>> PyQMForce::getCoulombScales() const
{
    return boost::make_tuple(this->coulomb_qm_atoms, this->coulomb_mm_atoms, this->coulomb_scales);
}

void PyQMForce::setCoulombScales(QVector<int> qm_atoms, QVector<int> mm_atoms, QVector<double> scales)
{
    checkQMCoulombScales(qm_atoms, mm_atoms, scales);

    this->coulomb_qm_atoms = qm_atoms;
    this->coulomb_mm_atoms = mm_atoms;
    this->coulomb_scales = scales;
}

boost::tuple<QMap<int, int>, QMap<int, QVector<int>>, QMap<int, double>> PyQMForce::getLinkAtoms() const
{
    return boost::make_tuple(this->mm1_to_qm, this->mm1_to_mm2, this->bond_scale_factors);
}

QVector<int> PyQMForce::getMM2Atoms() const
{
    return this->mm2_atoms;
}

QVector<int> PyQMForce::getNumbers() const
{
    return this->numbers;
}

QVector<double> PyQMForce::getCharges() const
{
    return this->charges;
}

QVector<double> PyQMForce::getCharges1() const
{
    return this->charges1;
}

void PyQMForce::setCharges1(QVector<double> charges1)
{
    this->charges1 = charges1;
}

double PyQMForce::getSwitchWidth() const
{
    return this->switch_width;
}

bool PyQMForce::getUseSwitch() const
{
    return this->use_switch;
}

const char *PyQMForce::typeName()
{
    return QMetaType::typeName(qMetaTypeId<PyQMForce>());
}

const char *PyQMForce::what() const
{
    return PyQMForce::typeName();
}

boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>>
PyQMForce::call(
    QVector<int> numbers_qm,
    QVector<double> charges_mm,
    QVector<QVector<double>> xyz_qm,
    QVector<QVector<double>> xyz_mm,
    QVector<QVector<double>> cell,
    QVector<int> idx_mm) const
{
    return this->callback.call(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell, idx_mm);
}

boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>, QVector<double>>
PyQMForce::call4(
    QVector<int> numbers_qm,
    QVector<double> charges_mm,
    QVector<QVector<double>> xyz_qm,
    QVector<QVector<double>> xyz_mm,
    QVector<QVector<double>> cell,
    QVector<int> idx_mm) const
{
    return this->callback.call4(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell, idx_mm);
}

/////////
///////// OpenMM Serialization
/////////

namespace OpenMM
{
    class PyQMForceProxy : public SerializationProxy
    {
    public:
        PyQMForceProxy() : SerializationProxy("PyQMForce") {
                           };

        void serialize(const void *object, SerializationNode &node) const
        {
            // Serialize the object.
            QByteArray data;
            QDataStream ds(&data, QIODevice::WriteOnly);
            PyQMForce pyqmforce = *static_cast<const PyQMForce *>(object);
            ds << pyqmforce;

            // Set the version.
            node.setIntProperty("version", 0);

            // Set the note attribute.
            node.setStringProperty("note",
                                   "This force only supports partial serialization, so can only be used "
                                   "within the same session and memory space.");

            // Set the data by converting the QByteArray to a hexidecimal string.
            node.setStringProperty("data", data.toHex().data());

            // The reaction field is set on the force from the MM force, so isn't streamed.
            const auto rf = pyqmforce.getReactionField();
            node.setDoubleProperty("rf_k", rf.k);
            node.setDoubleProperty("rf_c", rf.c);
            node.setDoubleProperty("rf_cutoff", rf.cutoff);
        };

        void *deserialize(const SerializationNode &node) const
        {
            // Check the version.
            int version = node.getIntProperty("version");
            if (version != 0)
            {
                throw OpenMM::OpenMMException("Unsupported version number");
            }

            // Get the data as a std::string.
            auto string = node.getStringProperty("data");

            // Convert to hexidecimal.
            auto hex = QByteArray::fromRawData(string.data(), string.size());

            // Convert to a QByteArray.
            auto data = QByteArray::fromHex(hex);

            // Deserialize the object.
            QDataStream ds(data);
            PyQMForce pyqmforce;

            try
            {
                ds >> pyqmforce;
            }
            catch (...)
            {
                throw OpenMM::OpenMMException("Unable to find UUID in the PyQMForce callback registry.");
            }

            if (node.hasProperty("rf_cutoff"))
            {
                QMReactionField rf;
                rf.k = node.getDoubleProperty("rf_k");
                rf.c = node.getDoubleProperty("rf_c");
                rf.cutoff = node.getDoubleProperty("rf_cutoff");
                pyqmforce.setReactionField(rf);
            }

            return new PyQMForce(pyqmforce);
        };
    };

    // Register the PyQMForce serialization proxy.
    extern "C" void registerPyQMSerializationProxies()
    {
        SerializationProxy::registerProxy(typeid(PyQMForce), new PyQMForceProxy());
    }
};

/////////
///////// Implementation of PyQMForceImpl
/////////

OpenMM::ForceImpl *PyQMForce::createImpl() const
{
    if (this->is_gpu_resident)
        return createDeviceQMForceImpl(*this);

#ifdef SIRE_USE_CUSTOMCPPFORCE
    return new PyQMForceImpl(*this);
#else
    throw SireError::unsupported(QObject::tr(
                                     "Unable to create an PyQMForceImpl because OpenMM::CustomCPPForceImpl "
                                     "is not available. You need to use OpenMM 8.1 or later."),
                                 CODELOC);
    return 0;
#endif
}

#ifdef SIRE_USE_CUSTOMCPPFORCE
PyQMForceImpl::PyQMForceImpl(const PyQMForce &owner) : OpenMM::CustomCPPForceImpl(owner),
                                                       owner(owner)
{
}

PyQMForceImpl::~PyQMForceImpl()
{
}

const PyQMForce &PyQMForceImpl::getOwner() const
{
    return this->owner;
}

double PyQMForceImpl::computeForce(
    OpenMM::ContextImpl &context,
    const std::vector<OpenMM::Vec3> &positions,
    std::vector<OpenMM::Vec3> &forces)
{
    // OpenMM reuses this buffer between calls, so clear stale forces.
    std::fill(forces.begin(), forces.end(), OpenMM::Vec3());

    // If this is the first step, then setup information for the neighbour list.
    if (this->step_count == 0)
    {
        // Store the cutoff as a double in Angstom.
        this->cutoff = this->owner.getCutoff().value();

        // The neighbour list cutoff is 20% larger than the cutoff.
        this->neighbour_list_cutoff = 1.2 * this->cutoff;

        // Store the neighbour list update frequency.
        this->neighbour_list_frequency = this->owner.getNeighbourListFrequency();

        // Flag whether a neighbour list is used.
        this->is_neighbour_list = this->neighbour_list_frequency > 0;

        // Cache switching function parameters.
        this->use_switch = this->owner.getUseSwitch();
        this->r_switch = (1.0 - this->owner.getSwitchWidth()) * this->cutoff;

        const auto scales = this->owner.getCoulombScales();
        this->coulomb_scales.clear();
        for (int i = 0; i < scales.get<0>().size(); ++i)
            this->coulomb_scales.insert(qmPairKey(scales.get<0>()[i], scales.get<1>()[i]), scales.get<2>()[i]);
    }

    // Get the current box vectors in nanometers.
    OpenMM::Vec3 box_x, box_y, box_z;
    context.getPeriodicBoxVectors(box_x, box_y, box_z);

    // Non-periodic systems use an infinite space, so nothing is re-imaged.
    const bool is_periodic = context.getSystem().usesPeriodicBoundaryConditions();
    const TriclinicBox box(
        Vector(10 * box_x[0], 10 * box_x[1], 10 * box_x[2]),
        Vector(10 * box_y[0], 10 * box_y[1], 10 * box_y[2]),
        Vector(10 * box_z[0], 10 * box_z[1], 10 * box_z[2]));
    const Cartesian cartesian;
    const Space &space = is_periodic ? static_cast<const Space &>(box) : cartesian;

    // Store the cell vectors in Angstrom.
    QVector<QVector<double>> cell = {
        {10 * box_x[0], 10 * box_x[1], 10 * box_x[2]},
        {10 * box_y[0], 10 * box_y[1], 10 * box_y[2]},
        {10 * box_z[0], 10 * box_z[1], 10 * box_z[2]}};

    if (not is_periodic)
        cell.clear();

    // Store the QM atomic indices and numbers.
    auto qm_atoms = this->owner.getAtoms();
    auto numbers = this->owner.getNumbers();

    // Store the link atom info. Link atoms are handled using the Charge Shift
    // method. See: https://www.ks.uiuc.edu/Research/qmmm
    const auto link_atoms = this->owner.getLinkAtoms();
    const auto mm1_to_qm = link_atoms.get<0>();
    const auto mm1_to_mm2 = link_atoms.get<1>();
    const auto bond_scale_factors = link_atoms.get<2>();
    const auto mm2_atoms = this->owner.getMM2Atoms();

    // Initialise a vector to hold the current positions for the QM atoms.
    QVector<QVector<double>> xyz_qm(qm_atoms.size());
    QVector<Vector> xyz_qm_vec(qm_atoms.size());

    // First loop over all QM atoms and store the positions.
    int i = 0;
    for (const auto &idx : qm_atoms)
    {
        const auto &pos = positions[idx];
        Vector qm_vec(10 * pos[0], 10 * pos[1], 10 * pos[2]);
        xyz_qm_vec[i] = qm_vec;
        i++;
    }

    // Make sure that the QM atoms are whole (unwrapped).
    xyz_qm_vec = space.makeWhole(xyz_qm_vec);

    // Get the center of the QM atoms. We will use this as a reference when
    // re-imaging the MM atoms. Also store the QM atoms in the xyz_qm vector.
    Vector center;
    i = 0;
    for (const auto &qm_vec : xyz_qm_vec)
    {
        xyz_qm[i] = QVector<double>({qm_vec[0], qm_vec[1], qm_vec[2]});
        center += qm_vec;
        i++;
    }
    center /= i;

    // Initialise a vector to hold the current positions and charges for the MM atoms.
    QVector<QVector<double>> xyz_mm;
    QVector<double> charges_mm;

    // Initialise a list to hold the indices of the MM atoms.
    QVector<int> idx_mm;

    // Store the current number of MM atoms.
    unsigned int num_mm = 0;

    // ds/dr of the quintic switching function (zero outside the switching region).
    // Defined at outer scope so the switching forces can use it after the
    // electrostatic-embedding block closes.
    auto switch_deriv = [&](double r) -> double
    {
        if (not this->use_switch or r <= this->r_switch or r >= this->cutoff)
            return 0.0;
        const double x = (r - this->r_switch) / (this->cutoff - this->r_switch);
        return -30.0 * x * x * (x - 1.0) * (x - 1.0) / (this->cutoff - this->r_switch);
    };

    // The MM atoms within the cutoff, with their switched charges. Declared at
    // outer scope for the same reason as switch_deriv above.
    QMSelection selection;

    // The QM1 and MM1 indices and bond scale factor for each link atom.
    QVector<int> link_qm1_idxs;
    QVector<int> link_mm1_idxs;
    QVector<double> link_scales;

    // The MM1 and MM2 indices, MM1-MM2 unit vector and bond length for each
    // pair of virtual point charges.
    QVector<int> virtual_mm1_idxs;
    QVector<int> virtual_mm2_idxs;
    QVector<Vector> virtual_normals;
    QVector<double> virtual_lengths;

    // The MM atoms, positions and charges of the Coulomb interactions that the
    // embedding replaces: the selected atoms, then the unswitched MM1 and MM2 atoms.
    QVector<int> coulomb_idxs;
    QVector<Vector> coulomb_vecs;
    QVector<double> coulomb_charges;

    // Add a link atom to the QM region for each QM-MM1 bond.
    for (const auto &idx : mm1_to_mm2.keys())
    {
        // Get the QM atom to which the current MM atom is bonded.
        const auto qm_idx = mm1_to_qm[idx];

        // Store the MM1 position in Sire Vector format, along with the
        // position of the QM atom to which it is bonded.
        Vector mm1_vec(10 * positions[idx][0], 10 * positions[idx][1], 10 * positions[idx][2]);
        Vector qm_vec(10 * positions[qm_idx][0], 10 * positions[qm_idx][1], 10 * positions[qm_idx][2]);

        // Work out the minimum image positions with respect to the reference position.
        mm1_vec = space.getMinimumImage(mm1_vec, center);
        qm_vec = space.getMinimumImage(qm_vec, center);

        // Work out the position of the link atom. Here we use a bond length
        // scale factor taken from the MM bond potential, i.e. R0(QM-L) / R0(QM-MM1),
        // where R0(QM-L) is the equilibrium bond length for the QM and link (L)
        // elements, and R0(QM-MM1) is the equilibrium bond length for the QM
        // and MM1 elements.
        const auto link_vec = qm_vec + bond_scale_factors[idx] * (mm1_vec - qm_vec);

        // Add to the QM positions.
        xyz_qm.append(QVector<double>({link_vec[0], link_vec[1], link_vec[2]}));

        // Store the link atom info so that its force can be split between
        // the QM1 and MM1 atoms.
        link_qm1_idxs.append(qm_idx);
        link_mm1_idxs.append(idx);
        link_scales.append(bond_scale_factors[idx]);

        // Append a hydrogen element to the numbers vector.
        numbers.append(1);
    }

    // The link atoms count as QM atoms for the cutoff and the centre. They are
    // marked with negative indices, -(k + 1) for link atom k.
    QVector<Vector> cutoff_qm_vecs = xyz_qm_vec;
    QVector<int> cutoff_qm_idxs = qm_atoms;

    for (int k = 0; k < link_qm1_idxs.size(); ++k)
    {
        const auto &link = xyz_qm[xyz_qm_vec.size() + k];
        cutoff_qm_vecs.append(Vector(link[0], link[1], link[2]));
        cutoff_qm_idxs.append(-(k + 1));
    }

    if (not link_qm1_idxs.isEmpty())
    {
        center = Vector();
        for (const auto &qm_vec : cutoff_qm_vecs)
            center += qm_vec;
        center /= cutoff_qm_vecs.size();
    }

    if (not this->box_warned and not this->owner.getIsMechanical() and is_periodic)
    {
        this->box_warned = warnIfQMBoxTooSmall(box_x, box_y, box_z, cutoff_qm_vecs, center, this->cutoff);
    }

    // If we are using electrostatic embedding, the work out the MM point charges and
    // build the neighbour list.
    if (not this->owner.getIsMechanical())
    {
        // Initialise a vector to hold the current positions and charges for the virtual
        // point charges.
        QVector<QVector<double>> xyz_virtual;
        QVector<double> charges_virtual;

        // Quintic switching function: scales charges smoothly to zero at the cutoff.
        // Continuous through second derivative; r_switch and use_switch cached at step 0.
        auto switching_function = [&](double r) -> double
        {
            if (not this->use_switch or r <= this->r_switch)
                return 1.0;
            if (r >= this->cutoff)
                return 0.0;
            const double x = (r - this->r_switch) / (this->cutoff - this->r_switch);
            return 1.0 - x * x * x * (6.0 * x * x - 15.0 * x + 10.0);
        };

        // Work out the MM point charges, and rebuild the neighbour list if needed.
        QVector<int> candidates;
        QSet<int> *neighbour_list = nullptr;

        if (not this->is_neighbour_list or this->step_count % this->neighbour_list_frequency == 0)
        {
            if (this->is_neighbour_list)
            {
                this->neighbour_list.clear();
                neighbour_list = &this->neighbour_list;
            }

            // Restraint anchor particles follow the atoms and have no charge.
            const int num_atoms = std::min<int>(positions.size(), this->owner.getCharges().size());

            // Exclude QM atoms or link atoms, which are handled later.
            for (int j = 0; j < num_atoms; ++j)
            {
                if (not qm_atoms.contains(j) and
                    not mm1_to_mm2.contains(j) and
                    not mm2_atoms.contains(j))
                {
                    candidates.append(j);
                }
            }
        }
        else
        {
            for (const auto j : this->neighbour_list)
                candidates.append(j);
            std::sort(candidates.begin(), candidates.end());
        }

        selection = selectQMAtoms(positions, candidates, this->owner.getCharges(), space,
                                  center, cutoff_qm_vecs, cutoff_qm_idxs, cutoff,
                                  switching_function, neighbour_list,
                                  this->neighbour_list_cutoff);

        for (int j = 0; j < selection.idxs.size(); ++j)
        {
            const auto &v = selection.xyz[j];
            xyz_mm.append(QVector<double>({v[0], v[1], v[2]}));
        }
        charges_mm = selection.charges;
        idx_mm = selection.idxs;

        coulomb_idxs = selection.idxs;
        coulomb_vecs = selection.xyz;
        coulomb_charges = selection.charges;

        auto add_coulomb_atom = [&](int idx)
        {
            const Vector vec(10 * positions[idx][0], 10 * positions[idx][1], 10 * positions[idx][2]);
            coulomb_idxs.append(idx);
            coulomb_vecs.append(space.getMinimumImage(vec, center));
            coulomb_charges.append(this->owner.getCharges()[idx]);
        };

        for (const auto idx : mm1_to_mm2.keys())
            add_coulomb_atom(idx);

        for (const auto idx : mm2_atoms)
            add_coulomb_atom(idx);

        // Handle link atoms via the Charge Shift method.
        // See: https://www.ks.uiuc.edu/Research/qmmm
        for (const auto &idx : mm1_to_mm2.keys())
        {
            // Store the MM1 position in Sire Vector format.
            Vector mm1_vec(10 * positions[idx][0], 10 * positions[idx][1], 10 * positions[idx][2]);

            // Work out the minimum image position with respect to the reference position.
            mm1_vec = space.getMinimumImage(mm1_vec, center);

            // Store the number of MM2 atoms.
            const auto num_mm2 = mm1_to_mm2[idx].size();

            // Store the fractional charge contribution to the MM2 atoms and
            // virtual point charges.
            const auto frac_charge = this->owner.getCharges()[idx] / num_mm2;

            // Loop over the MM2 atoms and perform charge shifting. Here the MM1
            // charge is redistributed over the MM2 atoms and two virtual point
            // charges are added either side of the MM2 atoms in order to preserve
            // the MM1-MM2 dipole.
            for (const auto &mm2_idx : mm1_to_mm2[idx])
            {
                // Store the MM2 position in Sire Vector format.
                Vector mm2_vec(10 * positions[mm2_idx][0], 10 * positions[mm2_idx][1], 10 * positions[mm2_idx][2]);

                // Work out the minimum image position with respect to the reference position.
                mm2_vec = space.getMinimumImage(mm2_vec, center);

                // Add to the MM positions.
                xyz_mm.append(QVector<double>({mm2_vec[0], mm2_vec[1], mm2_vec[2]}));

                // Add the charge and index.
                charges_mm.append(this->owner.getCharges()[mm2_idx] + frac_charge);
                idx_mm.append(mm2_idx);

                // Now add the virtual point charges.

                // Compute the normal vector from the MM1 to MM2 atom.
                const auto normal = (mm2_vec - mm1_vec).normalise();

                // Store the info needed to project the virtual point charge
                // forces onto the MM1 and MM2 atoms.
                virtual_mm1_idxs.append(idx);
                virtual_mm2_idxs.append(mm2_idx);
                virtual_normals.append(normal);
                virtual_lengths.append((mm2_vec - mm1_vec).length());

                // Positive direction. (Away from MM1 atom.)
                auto xyz = mm2_vec + VIRTUAL_PC_DELTA * normal;
                xyz_virtual.append(QVector<double>({xyz[0], xyz[1], xyz[2]}));
                charges_virtual.append(-frac_charge);

                // Negative direction (Towards MM1 atom.)
                xyz = mm2_vec - VIRTUAL_PC_DELTA * normal;
                xyz_virtual.append(QVector<double>({xyz[0], xyz[1], xyz[2]}));
                charges_virtual.append(frac_charge);
            }
        }

        // Store the current number of MM atoms.
        num_mm = xyz_mm.size();

        // If there are any virtual point charges, then add to the MM positions
        // and charges.
        if (xyz_virtual.size() > 0)
        {
            xyz_mm.append(xyz_virtual);
            charges_mm.append(charges_virtual);
        }
    }

    // Call the callback, requesting the optional dE/dcharges_mm fourth element.
    auto result = this->owner.call4(
        numbers,
        charges_mm,
        xyz_qm,
        xyz_mm,
        cell,
        idx_mm);

    // Extract the results. These will automatically be returned in OpenMM units.
    auto energy = result.get<0>();
    auto forces_qm = result.get<1>();
    auto forces_mm = result.get<2>();
    const auto dE_dcharges_mm = result.get<3>();

    // The current interpolation (weighting) parameter.
    double lambda;

    // Try to get the "lambda_emle" global parameter from the context.
    try
    {
        lambda = context.getParameter("lambda_emle");
    }
    catch (...)
    {
        // Try to get the "lambda_interpolate" global parameter from the context.
        try
        {
            lambda = context.getParameter("lambda_interpolate");
        }
        // Fall back on the lambda value stored in the PyQMForce object.
        catch (...)
        {
            lambda = this->owner.getLambda();
        }
    }

    // Clamp the lambda value.
    if (lambda < 0.0)
    {
        lambda = 0.0;
    }
    else if (lambda > 1.0)
    {
        lambda = 1.0;
    }

    // Now update the force vector.

    // First the QM atoms.
    for (int i = 0; i < qm_atoms.size(); i++)
    {
        // Get the index of the atom.
        const auto idx = qm_atoms[i];

        // Convert to OpenMM format.
        OpenMM::Vec3 omm_force(forces_qm[i][0], forces_qm[i][1], forces_qm[i][2]);

        // Update the force vector.
        forces[idx] = lambda * omm_force;
    }

    // Split the link atom forces between the QM1 and MM1 atoms, since the
    // link atom position is L = QM1 + g * (MM1 - QM1).
    for (int j = 0; j < link_qm1_idxs.size(); j++)
    {
        const auto i = qm_atoms.size() + j;

        OpenMM::Vec3 omm_force(forces_qm[i][0], forces_qm[i][1], forces_qm[i][2]);

        const auto g = link_scales[j];
        forces[link_qm1_idxs[j]] += lambda * (1.0 - g) * omm_force;
        forces[link_mm1_idxs[j]] += lambda * g * omm_force;
    }

    // Now the MM atoms.
    for (int i = 0; i < num_mm; i++)
    {
        // Get the index of the atom.
        const auto idx = idx_mm[i];

        // Convert to OpenMM format.
        OpenMM::Vec3 omm_force(forces_mm[i][0], forces_mm[i][1], forces_mm[i][2]);

        // Update the force vector.
        forces[idx] = lambda * omm_force;
    }

    // Subtract the Coulomb interactions that the embedding replaces.
    QVector<double> dEC_dq;
    double coulomb_energy = 0.0;

    if (not this->owner.getIsMechanical())
    {
        coulomb_energy = subtractQMCoulomb(qm_atoms, xyz_qm_vec, this->owner.getCharges(),
                                           coulomb_idxs, coulomb_vecs, coulomb_charges,
                                           this->coulomb_scales, this->owner.getReactionField(),
                                           lambda, forces, dEC_dq);

        // Add the forces from the positional dependence of the switching function.
        // dE/dq is in kJ/mol/e and ds/dr in 1/Angstrom, so scale by 10 for kJ/mol/nm.
        addQMSwitchingForces(
            selection,
            [&](int j)
            { return (j < dE_dcharges_mm.size() ? dE_dcharges_mm[j] : 0.0) - dEC_dq[j]; },
            switch_deriv, space, 10.0, lambda, link_qm1_idxs, link_mm1_idxs, link_scales, forces);
    }

    // Project the virtual point charge forces onto the MM1 and MM2 atoms, since
    // their positions are MM2 +/- delta * n, where n is the MM1-MM2 unit vector.
    for (int j = 0; j < virtual_mm1_idxs.size(); j++)
    {
        const auto i = num_mm + 2 * j;

        const Vector f_plus(forces_mm[i][0], forces_mm[i][1], forces_mm[i][2]);
        const Vector f_minus(forces_mm[i + 1][0], forces_mm[i + 1][1], forces_mm[i + 1][2]);

        // The component from the change in direction of n.
        const auto &n = virtual_normals[j];
        const auto f_diff = f_plus - f_minus;
        const auto f_rot = (VIRTUAL_PC_DELTA / virtual_lengths[j]) *
                           (f_diff - Vector::dot(f_diff, n) * n);

        const auto f_mm2 = f_plus + f_minus + f_rot;
        forces[virtual_mm2_idxs[j]] += lambda * OpenMM::Vec3(f_mm2[0], f_mm2[1], f_mm2[2]);
        forces[virtual_mm1_idxs[j]] -= lambda * OpenMM::Vec3(f_rot[0], f_rot[1], f_rot[2]);
    }

    // Update the step count.
    this->step_count++;

    // Finally, return the energy.
    return lambda * (energy - coulomb_energy);
}
#endif

/////////
///////// Implementation of PyQMEngine
/////////

PyQMEngine::PyQMEngine() : ConcreteProperty<PyQMEngine, QMEngine>()
{
    // Register the serialization proxies.
    OpenMM::registerPyQMSerializationProxies();
}

PyQMEngine::PyQMEngine(
    bp::object py_object,
    QString name,
    SireUnits::Dimension::Length cutoff,
    int neighbour_list_frequency,
    bool is_mechanical,
    double lambda,
    double switch_width,
    bool use_switch) : ConcreteProperty<PyQMEngine, QMEngine>(),
                       callback(py_object, name),
                       cutoff(cutoff),
                       neighbour_list_frequency(neighbour_list_frequency),
                       is_mechanical(is_mechanical),
                       lambda(lambda),
                       switch_width(switch_width),
                       use_switch(use_switch)
{
    // Register the serialization proxies.
    OpenMM::registerPyQMSerializationProxies();

    if (this->neighbour_list_frequency < 0)
    {
        neighbour_list_frequency = 0;
    }
    if (this->lambda < 0.0)
    {
        this->lambda = 0.0;
    }
    else if (this->lambda > 1.0)
    {
        this->lambda = 1.0;
    }
}

PyQMEngine::PyQMEngine(const PyQMEngine &other) : callback(other.callback),
                                                  cutoff(other.cutoff),
                                                  neighbour_list_frequency(other.neighbour_list_frequency),
                                                  is_mechanical(other.is_mechanical),
                                                  lambda(other.lambda),
                                                  switch_width(other.switch_width),
                                                  use_switch(other.use_switch),
                                                  atoms(other.atoms),
                                                  mm1_to_qm(other.mm1_to_qm),
                                                  mm1_to_mm2(other.mm1_to_mm2),
                                                  mm2_atoms(other.mm2_atoms),
                                                  bond_scale_factors(other.bond_scale_factors),
                                                  numbers(other.numbers),
                                                  charges(other.charges),
                                                  is_gpu_resident(other.is_gpu_resident),
                                                  is_end_states(other.is_end_states),
                                                  charges1(other.charges1),
                                                  coulomb_qm_atoms(other.coulomb_qm_atoms),
                                                  coulomb_mm_atoms(other.coulomb_mm_atoms),
                                                  coulomb_scales(other.coulomb_scales)
{
}

PyQMEngine &PyQMEngine::operator=(const PyQMEngine &other)
{
    this->callback = other.callback;
    this->cutoff = other.cutoff;
    this->neighbour_list_frequency = other.neighbour_list_frequency;
    this->is_mechanical = other.is_mechanical;
    this->lambda = other.lambda;
    this->switch_width = other.switch_width;
    this->use_switch = other.use_switch;
    this->atoms = other.atoms;
    this->mm1_to_qm = other.mm1_to_qm;
    this->mm1_to_mm2 = other.mm1_to_mm2;
    this->mm2_atoms = other.mm2_atoms;
    this->bond_scale_factors = other.bond_scale_factors;
    this->numbers = other.numbers;
    this->charges = other.charges;
    this->is_gpu_resident = other.is_gpu_resident;
    this->is_end_states = other.is_end_states;
    this->charges1 = other.charges1;
    this->coulomb_qm_atoms = other.coulomb_qm_atoms;
    this->coulomb_mm_atoms = other.coulomb_mm_atoms;
    this->coulomb_scales = other.coulomb_scales;
    return *this;
}

void PyQMEngine::setCallback(PyQMCallback callback)
{
    this->callback = callback;
}

PyQMCallback PyQMEngine::getCallback() const
{
    return this->callback;
}

void PyQMEngine::setLambda(double lambda)
{
    // Clamp the lambda value.
    if (lambda < 0.0)
    {
        lambda = 0.0;
    }
    else if (lambda > 1.0)
    {
        lambda = 1.0;
    }
    this->lambda = lambda;
}

double PyQMEngine::getLambda() const
{
    return this->lambda;
}

void PyQMEngine::setCutoff(SireUnits::Dimension::Length cutoff)
{
    this->cutoff = cutoff;
}

SireUnits::Dimension::Length PyQMEngine::getCutoff() const
{
    return this->cutoff;
}

int PyQMEngine::getNeighbourListFrequency() const
{
    return this->neighbour_list_frequency;
}

void PyQMEngine::setNeighbourListFrequency(int neighbour_list_frequency)
{
    // Assume anything less than zero means no neighbour list.
    if (neighbour_list_frequency < 0)
    {
        neighbour_list_frequency = 0;
    }
    this->neighbour_list_frequency = neighbour_list_frequency;
}

bool PyQMEngine::getIsMechanical() const
{
    return this->is_mechanical;
}

void PyQMEngine::setIsMechanical(bool is_mechanical)
{
    this->is_mechanical = is_mechanical;
}

bool PyQMEngine::getIsGpuResident() const
{
    return this->is_gpu_resident;
}

void PyQMEngine::setIsGpuResident(bool is_gpu_resident)
{
    this->is_gpu_resident = is_gpu_resident;
}

bool PyQMEngine::getIsEndStates() const
{
    return this->is_end_states;
}

void PyQMEngine::setIsEndStates(bool is_end_states)
{
    this->is_end_states = is_end_states;
}

QVector<int> PyQMEngine::getAtoms() const
{
    return this->atoms;
}

void PyQMEngine::setAtoms(QVector<int> atoms)
{
    this->atoms = atoms;
}

boost::tuple<QMap<int, int>, QMap<int, QVector<int>>, QMap<int, double>> PyQMEngine::getLinkAtoms() const
{
    return boost::make_tuple(this->mm1_to_qm, this->mm1_to_mm2, this->bond_scale_factors);
}

void PyQMEngine::setLinkAtoms(
    QMap<int, int> mm1_to_qm,
    QMap<int, QVector<int>> mm1_to_mm2,
    QMap<int, double> bond_scale_factors)
{
    this->mm1_to_qm = mm1_to_qm;
    this->mm1_to_mm2 = mm1_to_mm2;
    this->bond_scale_factors = bond_scale_factors;

    // Build a vector of all of the MM2 atoms.
    this->mm2_atoms.clear();
    for (const auto &mm2 : this->mm1_to_mm2.values())
    {
        this->mm2_atoms.append(mm2);
    }
}

QVector<int> PyQMEngine::getMM2Atoms() const
{
    return this->mm2_atoms;
}

QVector<int> PyQMEngine::getNumbers() const
{
    return this->numbers;
}

void PyQMEngine::setNumbers(QVector<int> numbers)
{
    this->numbers = numbers;
}

QVector<double> PyQMEngine::getCharges() const
{
    return this->charges;
}

QVector<double> PyQMEngine::getCharges1() const
{
    return this->charges1;
}

void PyQMEngine::setCharges1(QVector<double> charges1)
{
    this->charges1 = charges1;
}

void PyQMEngine::setCharges(QVector<double> charges)
{
    this->charges = charges;
}

boost::tuple<QVector<int>, QVector<int>, QVector<double>> PyQMEngine::getCoulombScales() const
{
    return boost::make_tuple(this->coulomb_qm_atoms, this->coulomb_mm_atoms, this->coulomb_scales);
}

void PyQMEngine::setCoulombScales(QVector<int> qm_atoms, QVector<int> mm_atoms, QVector<double> scales)
{
    checkQMCoulombScales(qm_atoms, mm_atoms, scales);

    this->coulomb_qm_atoms = qm_atoms;
    this->coulomb_mm_atoms = mm_atoms;
    this->coulomb_scales = scales;
}

double PyQMEngine::getSwitchWidth() const
{
    return this->switch_width;
}

void PyQMEngine::setSwitchWidth(double switch_width)
{
    if (switch_width < 0.0)
        switch_width = 0.0;
    else if (switch_width > 1.0)
        switch_width = 1.0;
    this->switch_width = switch_width;
}

bool PyQMEngine::getUseSwitch() const
{
    return this->use_switch;
}

void PyQMEngine::setUseSwitch(bool use_switch)
{
    this->use_switch = use_switch;
}

const char *PyQMEngine::typeName()
{
    return QMetaType::typeName(qMetaTypeId<PyQMEngine>());
}

const char *PyQMEngine::what() const
{
    return PyQMEngine::typeName();
}

boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>>
PyQMEngine::call(
    QVector<int> numbers_qm,
    QVector<double> charges_mm,
    QVector<QVector<double>> xyz_qm,
    QVector<QVector<double>> xyz_mm,
    QVector<QVector<double>> cell,
    QVector<int> idx_mm) const
{
    return this->callback.call(numbers_qm, charges_mm, xyz_qm, xyz_mm, cell, idx_mm);
}

QMForce *PyQMEngine::createForce() const
{
    auto *force = new PyQMForce(
        this->callback,
        this->cutoff,
        this->neighbour_list_frequency,
        this->is_mechanical,
        this->lambda,
        this->atoms,
        this->mm1_to_qm,
        this->mm1_to_mm2,
        this->bond_scale_factors,
        this->mm2_atoms,
        this->numbers,
        this->charges,
        this->switch_width,
        this->use_switch);

    force->setIsGpuResident(this->is_gpu_resident);
    force->setIsEndStates(this->is_end_states);
    force->setCharges1(this->charges1);
    force->setCoulombScales(this->coulomb_qm_atoms, this->coulomb_mm_atoms, this->coulomb_scales);

    return force;
}
