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

#ifndef SIREOPENMM_PYQM_H
#define SIREOPENMM_PYQM_H

#include "OpenMM.h"
#include "openmm/Force.h"
#ifdef SIRE_USE_CUSTOMCPPFORCE
#include "openmm/internal/ContextImpl.h"
#include "openmm/internal/CustomCPPForceImpl.h"
#endif

#include "boost/python.hpp"
#include <boost/tuple/tuple.hpp>

#include <QHash>
#include <QMap>
#include <QVector>

#include "sireglobal.h"

#include "SireUnits/dimensions.h"
#include "SireUnits/units.h"

#include "qmmm.h"

namespace bp = boost::python;

SIRE_BEGIN_HEADER

namespace SireOpenMM
{
    class PyQMCallback;
    class PyQMForce;
    struct DeviceQMPointers;
}

QDataStream &operator<<(QDataStream &, const SireOpenMM::PyQMCallback &);
QDataStream &operator>>(QDataStream &, SireOpenMM::PyQMCallback &);

QDataStream &operator<<(QDataStream &, const SireOpenMM::PyQMForce &);
QDataStream &operator>>(QDataStream &, SireOpenMM::PyQMForce &);

namespace SireOpenMM
{
    // A callback wrapper class to interface with external QM engines
    // via the CustomCPPForceImpl.
    class PyQMCallback
    {
        friend QDataStream & ::operator<<(QDataStream &, const PyQMCallback &);
        friend QDataStream & ::operator>>(QDataStream &, PyQMCallback &);

    public:
        //! Default constructor.
        PyQMCallback();

        //! Constructor
        /*! \param py_object
                A Python object that contains the callback function.

            \param name
                The name of a callback method that take the following arguments:
                    - numbers_qm: A list of atomic numbers for the atoms in the ML region.
                    - charges_mm: A list of the MM charges in mod electron charge.
                    - xyz_qm: A list of positions for the atoms in the ML region in Angstrom.
                    - xyz_mm: A list of positions for the atoms in the MM region in Angstrom.
                    - cell:   A list of the 3 cell vectors in Angstrom.
                    - idx_mm: A list of indices for MM atom indices in the QM/MM region.
                The callback should return a tuple containing:
                    - The energy in kJ/mol.
                    - A list of forces for the QM atoms in kJ/mol/nm.
                    - A list of forces for the MM atoms in kJ/mol/nm.
                If empty, then the object is assumed to be a callable.
         */
        PyQMCallback(bp::object, QString name = "");

        //! Call the callback function.
        /*! \param numbers_qm
                A vector of atomic numbers for the atoms in the ML region.

            \param charges_mm
                A vector of the charges on the MM atoms in mod electron charge.

            \param xyz_qm
                A vector of positions for the atoms in the ML region in Angstrom.

            \param xyz_mm
                A vector of positions for the atoms in the MM region in Angstrom.

            \param cell
                A vector of the 3 cell vectors in Angstrom.

            \param idx_mm
                A vector of MM atom indices. Note that len(idx_mm) <= len(charges_mm)
                since it only contains the indices of true MM atoms, not link atoms
                or virtual charges.

            \returns
                A tuple containing:
                    - The energy in kJ/mol.
                    - A vector of forces for the QM atoms in kJ/mol/nm.
                    - A vector of forces for the MM atoms in kJ/mol/nm.
                    - (Optional) The gradient of the energy w.r.t. the effective MM
                      charges in kJ/mol/e, used for the chain-rule switching correction.
         */
        boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>> call(
            QVector<int> numbers_qm,
            QVector<double> charges_mm,
            QVector<QVector<double>> xyz_qm,
            QVector<QVector<double>> xyz_mm,
            QVector<QVector<double>> cell,
            QVector<int> idx_mm) const;

        //! Call the callback and return an optional dE/dcharges_mm fourth element.
        /*! Same arguments as call(). The 4th element of the returned tuple is the
            gradient of the energy w.r.t. the effective MM charges (dE/dq_eff).
            If the callback returns only 3 elements the 4th is an empty vector,
            providing backward compatibility with existing callbacks.
         */
        boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>, QVector<double>>
        call4(
            QVector<int> numbers_qm,
            QVector<double> charges_mm,
            QVector<QVector<double>> xyz_qm,
            QVector<QVector<double>> xyz_mm,
            QVector<QVector<double>> cell,
            QVector<int> idx_mm) const;

        //! Call the callback with device pointers to the QM and MM positions
        //! (Angstrom), MM charges and cell (Angstrom), and to the output QM and
        //! MM forces (kJ/mol/nm) and energy (kJ/mol), all float64, the reaction
        //! field of the MM force, and the CUDA stream they are ordered on.
        void callDevice(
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
            quintptr stream) const;

        //! Ask a device callback to release what it holds for a stream.
        void releaseDevice(quintptr stream) const;

        //! Return the C++ name for this class.
        static const char *typeName();

        //! Return the C++ name for this class.
        const char *what() const;

    private:
        bp::object py_object;
        QString name;
        bool is_method = true;

        // Identifies the Python object in the registry when streamed. Kept by copies.
        QString uuid;
    };

    class PyQMForce : public QMForce
    {
        friend QDataStream & ::operator<<(QDataStream &, const PyQMForce &);
        friend QDataStream & ::operator>>(QDataStream &, PyQMForce &);

    public:
        //! Default constructor.
        PyQMForce();

        //! Constructor.
        /* \param callback
                The PyQMCallback object.

            \param cutoff
                The ML cutoff distance.

            \param neighbour_list_frequency
                The frequency at which the neighbour list is updated. (Number of steps.)
                If zero, then no neighbour list is used.

            \param is_mechanical
                A flag to indicate if mechanical embedding is being used.

            \param lambda
                The lambda weighting factor. This can be used to interpolate between
                potentials for end-state correction calculations.

            \param atoms
                A vector of atom indices for the QM region.

            \param mm1_to_qm
                A dictionary mapping link atom (MM1) indices to the QM atoms to
                which they are bonded.

            \param mm1_to_mm2
                A dictionary of link atoms indices (MM1) to a list of the MM
                atoms to which they are bonded (MM2).

            \param bond_scale_factors
                A dictionary of link atom indices (MM1) to a list of the bond
                length scale factors between the QM and MM1 atoms. The scale
                factors are the ratio of the equilibrium bond lengths for the
                QM-L (QM-link) atom and QM-MM1 atom, i.e. R0(QM-L) / R0(QM-MM1),
                taken from the MM force field parameters for the molecule.

            \param mm2_atoms
                A vector of MM2 atom indices.

            \param numbers
                A vector of atomic charges for all atoms in the system.

            \param charges
                A vector of atomic charges for all atoms in the system.
         */
        PyQMForce(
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
            double switch_width = 0.2,
            bool use_switch = true);

        //! Copy constructor.
        PyQMForce(const PyQMForce &other);

        //! Assignment operator.
        PyQMForce &operator=(const PyQMForce &other);

        //! Set the callback object.
        /*! \param callback
                A Python object that contains the callback function.
         */
        void setCallback(PyQMCallback callback);

        //! Get the callback object.
        /*! \returns
                A Python object that contains the callback function.
         */
        PyQMCallback getCallback() const;

        //! Get the lambda weighting factor.
        /*! \returns
                The lambda weighting factor.
         */
        double getLambda() const;

        //! Set the lambda weighting factor
        /* \param lambda
                The lambda weighting factor.
         */
        void setLambda(double lambda);

        //! Get the lambda weighting factor for the embedding energy.
        double getEmbedLambda() const;

        //! Set the lambda weighting factor for the embedding energy.
        void setEmbedLambda(double lambda);

        //! Get the QM cutoff distance.
        /*! \returns
                The QM cutoff distance.
         */
        SireUnits::Dimension::Length getCutoff() const;

        //! Get the neighbour list frequency.
        /*! \returns
                The neighbour list frequency.
         */
        int getNeighbourListFrequency() const;

        //! Get the mechanical embedding flag.
        /*! \returns
                A flag to indicate if mechanical embedding is being used.
         */
        bool getIsMechanical() const;

        //! Get whether the callback is evaluated on GPU-resident data.
        bool getIsGpuResident() const;

        //! Set whether the callback is evaluated on GPU-resident data.
        void setIsGpuResident(bool is_gpu_resident);

        //! Get whether the force interpolates between the ML energies of two end states.
        bool getIsEndStates() const;

        //! Set whether the force interpolates between the ML energies of two end states.
        void setIsEndStates(bool is_end_states);

        //! Call the device callback, holding the GIL.
        void callDevice(const DeviceQMPointers &pointers) const;

        //! Ask the device callback to release what it holds for a stream.
        void releaseDevice(quintptr stream) const;

        //! Get the indices of the atoms in the QM region.
        /*! \returns
                A vector of atom indices for the QM region.
         */
        QVector<int> getAtoms() const;

        //! Get the Coulomb scale factors of the QM-MM atom pairs in the MM
        //! force that aren't one, as (QM atoms, MM atoms, scale factors).
        boost::tuple<QVector<int>, QVector<int>, QVector<double>> getCoulombScales() const;

        //! Set the Coulomb scale factors of the QM-MM atom pairs in the MM
        //! force that aren't one, e.g. excluded and 1-4 pairs.
        void setCoulombScales(QVector<int> qm_atoms, QVector<int> mm_atoms, QVector<double> scales);

        //! Get the link atoms associated with each QM atom.
        /*! \returns
                A tuple containing:

            mm1_to_qm
                A dictionary mapping link atom (MM1) indices to the QM atoms to
                which they are bonded.

            mm1_to_mm2
                A dictionary of link atoms indices (MM1) to a list of the MM
                atoms to which they are bonded (MM2).

            bond_scale_factors
                A dictionary of link atom indices (MM1) to a list of the bond
                length scale factors between the QM and MM1 atoms. The scale
                factors are the ratio of the equilibrium bond lengths for the
                QM-L (QM-link) atom and QM-MM1 atom, i.e. R0(QM-L) / R0(QM-MM1),
                taken from the MM force field parameters for the molecule.

        */
        boost::tuple<QMap<int, int>, QMap<int, QVector<int>>, QMap<int, double>> getLinkAtoms() const;

        //! Get the vector of MM2 atoms.
        /*! \returns
                A vector of MM2 atom indices.
         */
        QVector<int> getMM2Atoms() const;

        //! Get the atomic numbers for the atoms in the QM region.
        /*! \returns
                A vector of atomic numbers for the atoms in the QM region.
         */
        QVector<int> getNumbers() const;

        //! Get the atomic charges of all atoms in the system.
        /*! \returns
                A vector of atomic charges for all atoms in the system.
         */
        QVector<double> getCharges() const;

        //! Get the charges of all atoms in the system in the perturbed end state,
        //! or an empty vector if they are the same as 'getCharges'.
        QVector<double> getCharges1() const;

        //! Set the charges of all atoms in the system in the perturbed end state.
        void setCharges1(QVector<double> charges1);

        //! Get the switch width.
        /*! \returns
                The switch width as a fraction of the cutoff.
         */
        double getSwitchWidth() const;

        //! Get whether a switching function is used.
        /*! \returns
                Whether a switching function is used.
         */
        bool getUseSwitch() const;

        //! Return the C++ name for this class.
        static const char *typeName();

        //! Return the C++ name for this class.
        const char *what() const;

        //! Call the callback function.
        /*! \returns A tuple: (energy, forces_qm, forces_mm). */
        boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>> call(
            QVector<int> numbers_qm,
            QVector<double> charges_mm,
            QVector<QVector<double>> xyz_qm,
            QVector<QVector<double>> xyz_mm,
            QVector<QVector<double>> cell,
            QVector<int> idx_mm) const;

        //! Call the callback, returning optional dE/dcharges_mm as fourth element.
        boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>, QVector<double>>
        call4(
            QVector<int> numbers_qm,
            QVector<double> charges_mm,
            QVector<QVector<double>> xyz_qm,
            QVector<QVector<double>> xyz_mm,
            QVector<QVector<double>> cell,
            QVector<int> idx_mm) const;

    protected:
        OpenMM::ForceImpl *createImpl() const;

    private:
        PyQMCallback callback;
        SireUnits::Dimension::Length cutoff;
        int neighbour_list_frequency;
        bool is_mechanical;
        double lambda;
        double switch_width;
        bool use_switch;
        QVector<int> atoms;
        QMap<int, int> mm1_to_qm;
        QMap<int, QVector<int>> mm1_to_mm2;
        QMap<int, double> bond_scale_factors;
        QVector<int> mm2_atoms;
        QVector<int> numbers;
        QVector<double> charges;
        bool is_gpu_resident = false;
        double embed_lambda = 1.0;
        bool is_end_states = false;
        QVector<double> charges1;
        QVector<int> coulomb_qm_atoms;
        QVector<int> coulomb_mm_atoms;
        QVector<double> coulomb_scales;
    };

#ifdef SIRE_USE_CUSTOMCPPFORCE
    class PyQMForceImpl : public OpenMM::CustomCPPForceImpl
    {
    public:
        PyQMForceImpl(const PyQMForce &owner);

        ~PyQMForceImpl();

        double computeForce(OpenMM::ContextImpl &context,
                            const std::vector<OpenMM::Vec3> &positions,
                            std::vector<OpenMM::Vec3> &forces);

        const PyQMForce &getOwner() const;

    private:
        const PyQMForce &owner;
        unsigned long long step_count = 0;
        double cutoff;
        double r_switch;
        bool use_switch;
        bool is_neighbour_list;
        int neighbour_list_frequency;
        double neighbour_list_cutoff;
        QSet<int> neighbour_list;
        QHash<qint64, double> coulomb_scales;
        bool box_warned = false;
    };
#endif

    class PyQMEngine : public SireBase::ConcreteProperty<PyQMEngine, QMEngine>
    {
    public:
        //! Default constructor.
        PyQMEngine();

        //! Constructor
        /*! \param py_object
                A Python object.

            \param name
                The name of the callback method. If empty, then the object is
                assumed to be a callable.

            \param cutoff
                The ML cutoff distance.

            \param neighbour_list_frequency
                The frequency at which the neighbour list is updated. (Number of steps.)
                If zero, then no neighbour list is used.

            \param is_mechanical
                A flag to indicate if mechanical embedding is being used.

            \param lambda
                The lambda weighting factor. This can be used to interpolate between
                potentials for end-state correction calculations.
         */
        PyQMEngine(
            bp::object,
            QString method = "",
            SireUnits::Dimension::Length cutoff = 7.5 * SireUnits::angstrom,
            int neighbour_list_frequency = 0,
            bool is_mechanical = false,
            double lambda = 1.0,
            double switch_width = 0.2,
            bool use_switch = true);

        //! Copy constructor.
        PyQMEngine(const PyQMEngine &other);

        //! Assignment operator.
        PyQMEngine &operator=(const PyQMEngine &other);

        //! Set the callback object.
        /*! \param callback
                A Python object that contains the callback function.
         */
        void setCallback(PyQMCallback callback);

        //! Get the callback object.
        /*! \returns
                A Python object that contains the callback function.
         */
        PyQMCallback getCallback() const;

        //! Get the lambda weighting factor.
        /*! \returns
                The lambda weighting factor.
         */
        double getLambda() const;

        //! Set the lambda weighting factor.
        /*! \param lambda
                The lambda weighting factor.
         */
        void setLambda(double lambda);

        //! Get the QM cutoff distance.
        /*! \returns
                The QM cutoff distance.
         */
        SireUnits::Dimension::Length getCutoff() const;

        //! Set the QM cutoff distance.
        /*! \param cutoff
                The QM cutoff distance.
         */
        void setCutoff(SireUnits::Dimension::Length cutoff);

        //! Get the neighbour list frequency.
        /*! \returns
                The neighbour list frequency.
         */
        int getNeighbourListFrequency() const;

        //! Set the neighbour list frequency.
        /*! \param neighbour_list_frequency
                The neighbour list frequency.
         */
        void setNeighbourListFrequency(int neighbour_list_frequency);

        //! Get the mechanical embedding flag.
        /*! \returns
                A flag to indicate if mechanical embedding is being used.
         */
        bool getIsMechanical() const;

        //! Set the mechanical embedding flag.
        /*! \param is_mechanical
                A flag to indicate if mechanical embedding is being used.
         */
        void setIsMechanical(bool is_mechanical);

        //! Get whether the callback is evaluated on GPU-resident data.
        bool getIsGpuResident() const;

        //! Set whether the callback is evaluated on GPU-resident data.
        void setIsGpuResident(bool is_gpu_resident);

        //! Get whether the engine interpolates between the ML energies of two end states.
        bool getIsEndStates() const;

        //! Set whether the engine interpolates between the ML energies of two end
        //! states. The GPU-resident callback then applies the lambda weights.
        void setIsEndStates(bool is_end_states);

        //! Get the indices of the atoms in the QM region.
        /*! \returns
                A vector of atom indices for the QM region.
         */
        QVector<int> getAtoms() const;

        //! Set the list of atom indices for the QM region.
        /*! \param atoms
                A vector of atom indices for the QM region.
         */
        void setAtoms(QVector<int> atoms);

        //! Get the link atoms associated with each QM atom.
        /*! \returns
                A tuple containing:

            mm1_to_qm
                A dictionary mapping link atom (MM1) indices to the QM atoms to
                which they are bonded.

            mm1_to_mm2
                A dictionary of link atoms indices (MM1) to a list of the MM
                atoms to which they are bonded (MM2).

            bond_scale_factors
                A dictionary of link atom indices (MM1) to a list of the bond
                length scale factors between the QM and MM1 atoms. The scale
                factors are the ratio of the equilibrium bond lengths for the
                QM-L (QM-link) atom and QM-MM1 atom, i.e. R0(QM-L) / R0(QM-MM1),
                taken from the MM force field parameters for the molecule.

        */
        boost::tuple<QMap<int, int>, QMap<int, QVector<int>>, QMap<int, double>> getLinkAtoms() const;

        //! Set the link atoms associated with each QM atom.
        /*! \param mm1_to_qm
                A dictionary mapping link atom (MM1) indices to the QM atoms to
                which they are bonded.

            \param mm1_to_mm2
                A dictionary of link atoms indices (MM1) to a list of the MM
                atoms to which they are bonded (MM2).

            \param bond_scale_factors
                A dictionary of link atom indices (MM1) to a list of the bond
                length scale factors between the QM and MM1 atoms. The scale
                factors are the ratio of the equilibrium bond lengths for the
                QM-L (QM-link) atom and QM-MM1 atom, i.e. R0(QM-L) / R0(QM-MM1),
                taken from the MM force field parameters for the molecule.

        */
        void setLinkAtoms(QMap<int, int> mm1_to_qm, QMap<int, QVector<int>> mm1_to_mm2, QMap<int, double> bond_scale_factors);

        //! Get the vector of MM2 atoms.
        /*! \returns
                A vector of MM2 atom indices.
         */
        QVector<int> getMM2Atoms() const;

        //! Get the atomic numbers for the atoms in the QM region.
        /*! \returns
                A vector of atomic numbers for the atoms in the QM region.
         */
        QVector<int> getNumbers() const;

        //! Set the atomic numbers for the atoms in the QM region.
        /*! \param numbers
                A vector of atomic numbers for the atoms in the QM region.
         */
        void setNumbers(QVector<int> numbers);

        //! Get the atomic charges of all atoms in the system.
        /*! \returns
                A vector of atomic charges for all atoms in the system.
         */
        QVector<double> getCharges() const;

        //! Set the atomic charges of all atoms in the system.
        /*! \param charges
                A vector of atomic charges for all atoms in the system.
         */
        void setCharges(QVector<double> charges);

        //! Get the charges of all atoms in the system in the perturbed end state,
        //! or an empty vector if they are the same as 'getCharges'.
        QVector<double> getCharges1() const;

        //! Set the charges of all atoms in the system in the perturbed end state,
        //! which an end-states engine passes to the model for that end state.
        void setCharges1(QVector<double> charges1);

        //! Get the Coulomb scale factors of the QM-MM atom pairs in the MM
        //! force that aren't one, as (QM atoms, MM atoms, scale factors).
        boost::tuple<QVector<int>, QVector<int>, QVector<double>> getCoulombScales() const;

        //! Set the Coulomb scale factors of the QM-MM atom pairs in the MM
        //! force that aren't one, e.g. excluded and 1-4 pairs. The Coulomb
        //! interactions that the embedding replaces are scaled in the same way.
        void setCoulombScales(QVector<int> qm_atoms, QVector<int> mm_atoms, QVector<double> scales);

        //! Get the switch width.
        /*! \returns
                The switch width as a fraction of the cutoff.
         */
        double getSwitchWidth() const;

        //! Set the switch width.
        /*! \param switch_width
                The switch width as a fraction of the cutoff (0 to 1).
         */
        void setSwitchWidth(double switch_width);

        //! Get whether a switching function is used.
        /*! \returns
                Whether a switching function is used.
         */
        bool getUseSwitch() const;

        //! Set whether a switching function is used.
        /*! \param use_switch
                Whether to use a switching function.
         */
        void setUseSwitch(bool use_switch);

        //! Return the C++ name for this class.
        static const char *typeName();

        //! Return the C++ name for this class.
        const char *what() const;

        //! Call the callback function.
        /*! \param numbers_qm
                A vector of atomic numbers for the atoms in the ML region.

            \param charges_mm
                A vector of the charges on the MM atoms in mod electron charge.

            \param xyz_qm
                A vector of positions for the atoms in the ML region in Angstrom.

            \param xyz_mm
                A vector of positions for the atoms in the MM region in Angstrom.

            \param cell
                A vector of the 3 cell vectors in Angstrom.

            \param idx_mm
                A vector of MM atom indices. Note that len(idx_mm) <= len(charges_mm)
                since it only contains the indices of true MM atoms, not link atoms
                or virtual charges.

            \returns
                A tuple containing:
                    - The energy in kJ/mol.
                    - A vector of forces for the QM atoms in kJ/mol/nm.
                    - A vector of forces for the MM atoms in kJ/mol/nm.
                    - (Optional) The gradient of the energy w.r.t. the effective MM
                      charges in kJ/mol/e, used for the chain-rule switching correction.
         */
        boost::tuple<double, QVector<QVector<double>>, QVector<QVector<double>>> call(
            QVector<int> numbers_qm,
            QVector<double> charges_mm,
            QVector<QVector<double>> xyz_qm,
            QVector<QVector<double>> xyz_mm,
            QVector<QVector<double>> cell,
            QVector<int> idx_mm) const;

        //! Create an EMLE force object.
        QMForce *createForce() const;

    private:
        PyQMCallback callback;
        SireUnits::Dimension::Length cutoff;
        int neighbour_list_frequency;
        bool is_mechanical;
        double lambda;
        double switch_width;
        bool use_switch;
        QVector<int> atoms;
        QMap<int, int> mm1_to_qm;
        QMap<int, QVector<int>> mm1_to_mm2;
        QMap<int, double> bond_scale_factors;
        QVector<int> mm2_atoms;
        QVector<int> numbers;
        QVector<double> charges;
        bool is_gpu_resident = false;
        bool is_end_states = false;
        QVector<double> charges1;
        QVector<int> coulomb_qm_atoms;
        QVector<int> coulomb_mm_atoms;
        QVector<double> coulomb_scales;
    };
}

SIRE_DECLARE_METATYPE(SireOpenMM::PyQMCallback)
SIRE_DECLARE_METATYPE(SireOpenMM::PyQMForce)
SIRE_DECLARE_METATYPE(SireOpenMM::PyQMEngine)

SIRE_EXPOSE_CLASS(SireOpenMM::PyQMCallback)
SIRE_EXPOSE_CLASS(SireOpenMM::PyQMForce)
SIRE_EXPOSE_CLASS(SireOpenMM::PyQMEngine)

SIRE_END_HEADER

#endif
