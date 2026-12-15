#ifndef SIREOPENMM_OPENMMMOLECULE_H
#define SIREOPENMM_OPENMMMOLECULE_H

#include <OpenMM.h>

#include "SireMol/atom.h"
#include "SireMol/core.h"
#include "SireMol/moleculeinfo.h"
#include "SireMol/selector.hpp"

#include "SireMM/amberparams.h"
#include "SireMM/angle.h"
#include "SireMM/bond.h"
#include "SireMM/dihedral.h"
#include "SireMM/excludedpairs.h"
#include "SireMM/mmdetail.h"

#include <boost/tuple/tuple.hpp>

SIRE_BEGIN_HEADER

namespace SireOpenMM
{

    /** Describes a virtual site (extra point) in an OpenMM molecule.
     *  Used for 4- and 5-point water models such as OPC, TIP4P, and TIP5P.
     */
    struct VirtualSiteInfo
    {
        enum Type
        {
            ThreeParticleAverage, // used for 4-point water (OPC, TIP4P)
            OutOfPlane            // used for 5-point water (TIP5P)
        };

        Type type;
        int vsite_idx;              // molecule-local index of the virtual site atom
        int p1_idx, p2_idx, p3_idx; // molecule-local parent indices (O, H1, H2)

        // Weights for ThreeParticleAverageSite: pos = w1*p1 + w2*p2 + w3*p3
        double w1, w2, w3;

        // Weights for OutOfPlaneSite: pos = p1 + w12*(p2-p1) + w13*(p3-p1) + wCross*(p2-p1)x(p3-p1)
        double w12, w13, wCross;
    };

    /** Internal class used to hold all of the extracted information
     *  of an OpenMM Molecule. You should not use this outside
     *  of the sire_to_openmm_system function. It holds lots of scratch
     *  data that may change in the future.
     */
    class OpenMMMolecule
    {
    public:
        enum CONSTRAIN_TYPE
        {
            CONSTRAIN_NONE = 0x00000000,
            CONSTRAIN_BONDS = 0x00000001,
            CONSTRAIN_HBONDS = 0x00000010,
            CONSTRAIN_HANGLES = 0x00001000,
            CONSTRAIN_NOT_PERTURBED = 0x00010000,
            CONSTRAIN_NOT_HEAVY_PERTURBED = 0x00100000,
            CONSTRAIN_AUTO = 0x01000000,
            CONSTRAIN_AUTO_BONDS = CONSTRAIN_BONDS | CONSTRAIN_AUTO,
        };

        OpenMMMolecule();
        OpenMMMolecule(const SireMol::Molecule &mol,
                       int start_atom_idx,
                       const SireBase::PropertyMap &map);

        ~OpenMMMolecule();

        bool operator==(const OpenMMMolecule &other) const;
        bool operator!=(const OpenMMMolecule &other) const;

        void copyInCoordsAndVelocities(OpenMM::Vec3 *coords,
                                       OpenMM::Vec3 *velocities) const;

        bool isPerturbable() const;

        QVector<double> getCharges() const;
        QVector<double> getSigmas() const;
        QVector<double> getEpsilons() const;
        QVector<double> getAlphas() const;
        QVector<double> getKappas() const;

        QVector<double> getBondKs() const;
        QVector<double> getBondLengths() const;

        QVector<double> getAngleKs() const;
        QVector<double> getAngleSizes() const;

        QVector<qint8> getTorsionPeriodicities() const;
        QVector<double> getTorsionPhases() const;
        QVector<double> getTorsionKs() const;

        QVector<double> getCMAPGrids() const;
        QVector<int> getCMAPGridSizes() const;

        QVector<boost::tuple<qint32, qint32>> getExceptionAtoms() const;

        QVector<boost::tuple<qint32, qint32>> getGhostPairs() const;

        QVector<double> getChargeScales() const;
        QVector<double> getLJScales() const;

        bool isGhostAtom(int atom) const;

        int nAtoms() const;
        int nGhostAtoms() const;

        boost::tuple<int, int, double, double, double>
        getException(int atom0, int atom1,
                     int start_index,
                     double coul_14_scl,
                     double lj_14_scl) const;

        /** All the member data is public as this is an internal
         *  class. This class should not be used outside of
         *  this SireOpenMM converter library.
         *
         *  Any values are in the internal units of OpenMM
         */
        SireMol::MolNum number;

        /** The molecule info that contains metadata about the molecule */
        SireMol::MoleculeInfo molinfo;

        /** All of the atoms, in the order they should appear in the
         *  OpenMM context
         */
        SireMol::Selector<SireMol::Atom> atoms;

        /** The forcefield info that contains metadata about the parameters */
        SireMM::MMDetail ffinfo;

        /** Coordinates */
        QVector<OpenMM::Vec3> coords;

        /** Velocities */
        QVector<OpenMM::Vec3> vels;

        /** Masses */
        QVector<double> masses;

        /** Indexes of light atoms */
        QSet<qint32> light_atoms;

        /** Charge and LJ parameters (sigma / epsilon) */
        QVector<boost::tuple<double, double, double>> cljs;

        /** Set of 1-4 or excluded pairs
            (with coulomb and LJ scaling factors) */
        QVector<boost::tuple<qint32, qint32, double, double>> exception_params;

        /** All the bond parameters */
        QVector<boost::tuple<qint32, qint32, double, double>> bond_params;

        /** All the angle parameters */
        QVector<boost::tuple<qint32, qint32, qint32, double, double>> ang_params;

        /** All the dihedral and improper parameters */
        QVector<boost::tuple<qint32, qint32, qint32, qint32, qint32, double, double>> dih_params;

        /** All the CMAP parameters (atom0..4 indices, CMAPParameter) */
        QVector<boost::tuple<qint32, qint32, qint32, qint32, qint32, SireMM::CMAPParameter>> cmap_params;

        /** Virtual site definitions for extra-point water models (OPC, TIP4P, TIP5P) */
        QVector<VirtualSiteInfo> virtual_sites;

        /** All the constraints */
        QVector<boost::tuple<qint32, qint32, double>> constraints;

        /** All of the perturbable constraints - these include the r0 values */
        QVector<boost::tuple<qint32, qint32, double, double>> perturbable_constraints;

        /** The molecule perturbed molecule, if this is perturbable */
        std::shared_ptr<OpenMMMolecule> perturbed;

        /** The indicies of the added exceptions - only populated
         *  if this is a peturbable molecule */
        QHash<QString, QVector<boost::tuple<int, int>>> exception_idxs;

        /** The property map used to get the perturbable properties -
         *  this is only non-default if the molecule is perturbable
         */
        SireBase::PropertyMap perturtable_map;

        /** The atoms that are missing any internal parameters */
        QSet<qint32> unbonded_atoms;

        /** Whether each atom is a real QM atom of an end-states QM engine in
         *  this end state, whose bonds get their energy from the QM force.
         *  Empty if there is no such engine.
         */
        QVector<bool> ml_real_atoms;

        /** Alpha values for all of the atoms. This is equal to zero for
         *  non-ghost atoms, and one for ghost atoms
         */
        QVector<double> alphas;

        /** Kappa values for all of the atoms. This is equal to zero for
         *  non-ghost atoms, and one for ghost atoms
         */
        QVector<double> kappas;

        /** The indexes of atoms that become ghosts in the
         *  perturbed state
         */
        QSet<qint32> to_ghost_idxs;

        /** The indexes of atoms that are ghosts in the reference
         *  state and are real in the perturbed state
         */
        QSet<qint32> from_ghost_idxs;

        /** Pairs of atom indices (molecule-local) whose bond is present
         *  at λ=0 but absent at λ=1 (ring-breaking). Already swapped if
         *  swap_end_states was active at construction time.
         */
        QVector<QPair<qint32, qint32>> ring_breaking_pairs;

        /** Pairs of atom indices (molecule-local) whose bond is absent
         *  at λ=0 but present at λ=1 (ring-making). Already swapped if
         *  swap_end_states was active at construction time.
         */
        QVector<QPair<qint32, qint32>> ring_making_pairs;

        /** What type of constraint to use */
        qint32 constraint_type;

        /** What type of constraint to use when the bond/angle involves
         *  perturbable atoms */
        qint32 perturbable_constraint_type;

        /** Whether each dihedral is an improper */
        QVector<bool> is_improper;

        /** Whether each atom is within the REST2 region */
        QVector<bool> is_rest2;

        /** The starting index of the first OpenMM atom in the original Sire system. */
        int start_atom_idx;

        /** Virtual site properties */
        bool has_vs;
        int n_vs;
        SireBase::Properties vs_parents;
        SireBase::PropertyList vs_charges;
        SireBase::Properties vs_properties;

    private:
        void constructFromAmber(const SireMol::Molecule &mol,
                                const SireMM::AmberParams &params,
                                const SireMM::AmberParams &params1,
                                const SireBase::PropertyMap &map,
                                bool is_perturbable);

        void buildExceptions(const SireMol::Molecule &mol,
                             QSet<qint64> &constrained_pairs,
                             const SireBase::PropertyMap &map);

        void alignInternals(const SireBase::PropertyMap &map);
    };

    /** This class holds all of the information of an OpenMM molecule
     *  that can be perturbed using a LambdaSchedule. The data is held
     *  in easy-to-access arrays, with guarantees that the arrays are
     *  compatible and the data is aligned.
     */
    class PerturbableOpenMMMolecule : public SireBase::ConcreteProperty<PerturbableOpenMMMolecule, SireBase::Property>
    {
    public:
        PerturbableOpenMMMolecule();

        PerturbableOpenMMMolecule(const OpenMMMolecule &mol,
                                  const SireBase::PropertyMap &map = SireBase::PropertyMap());

        PerturbableOpenMMMolecule(const SireMol::Molecule &mol,
                                  int start_atom_idx,
                                  const SireBase::PropertyMap &map = SireBase::PropertyMap());

        PerturbableOpenMMMolecule(const PerturbableOpenMMMolecule &other);

        ~PerturbableOpenMMMolecule();

        bool operator==(const PerturbableOpenMMMolecule &other) const;
        bool operator!=(const PerturbableOpenMMMolecule &other) const;

        PerturbableOpenMMMolecule &operator=(const PerturbableOpenMMMolecule &other);

        static const char *typeName();

        const char *what() const;

        QString toString() const;

        PerturbableOpenMMMolecule *clone() const;

        bool isNull() const;

        QVector<double> getAlphas0() const;
        QVector<double> getAlphas1() const;

        QVector<double> getKappas0() const;
        QVector<double> getKappas1() const;

        QVector<double> getCharges0() const;
        QVector<double> getCharges1() const;

        QVector<double> getSigmas0() const;
        QVector<double> getSigmas1() const;
        QVector<double> getEpsilons0() const;
        QVector<double> getEpsilons1() const;

        QVector<double> getBondKs0() const;
        QVector<double> getBondKs1() const;
        QVector<double> getBondLengths0() const;
        QVector<double> getBondLengths1() const;

        QVector<double> getAngleKs0() const;
        QVector<double> getAngleKs1() const;
        QVector<double> getAngleSizes0() const;
        QVector<double> getAngleSizes1() const;

        QVector<double> getTorsionKs0() const;
        QVector<double> getTorsionKs1() const;
        QVector<qint8> getTorsionPeriodicities0() const;
        QVector<qint8> getTorsionPeriodicities1() const;
        QVector<double> getTorsionPhases0() const;
        QVector<double> getTorsionPhases1() const;

        const QVector<double> &getCMAPGrids0() const;
        const QVector<double> &getCMAPGrids1() const;
        const QVector<int> &getCMAPGridSizes() const;

        /** Return the 5-atom indices (molecule-local) for each CMAP torsion,
         *  in the same order as getCMAPGridSizes(). Used for REST2 scaling. */
        QVector<boost::tuple<qint32, qint32, qint32, qint32, qint32>> getCMAPAtoms() const;

        QVector<double> getChargeScales0() const;
        QVector<double> getChargeScales1() const;
        QVector<double> getLJScales0() const;
        QVector<double> getLJScales1() const;

        QSet<qint32> getToGhostIdxs() const;
        QSet<qint32> getFromGhostIdxs() const;

        int getStartAtomIdx() const;
        bool isRest2(int atom) const;

        bool isGhostAtom(int atom) const;

        QVector<boost::tuple<qint32, qint32>> getExceptionAtoms() const;

        QVector<boost::tuple<qint32, qint32>> getExceptionIndicies(const QString &name) const;

        void setExceptionIndicies(const QString &name,
                                  const QVector<boost::tuple<int, int>> &exception_idxs);

        QVector<boost::tuple<qint32, qint32>> getGhostPairAtoms() const;

        QVector<boost::tuple<qint32, qint32>> getGhostPairIndicies() const;

        void setGhostPairIndicies(const QVector<boost::tuple<qint32, qint32>> &ghost_pair_idxs);

        QVector<boost::tuple<qint32, qint32>> getRFExceptionIndicies() const;

        void setRFExceptionIndicies(const QVector<boost::tuple<qint32, qint32>> &rf_exception_idxs);

        void setConstraintIndicies(const QVector<qint32> &constraint_idxs);

        QVector<qint32> getConstraintIndicies() const;

        boost::tuple<QVector<qint32>, QVector<double>, QVector<double>> getPerturbableConstraints() const;

        QVector<boost::tuple<qint32, qint32, double, double>> getPerturbableConstraintsWithAtoms() const;

        QList<SireMol::Atom> atoms() const;
        QList<SireMM::Bond> bonds() const;
        QList<SireMM::Angle> angles() const;
        QList<SireMM::Dihedral> torsions() const;

        QVector<bool> getIsImproper() const;

    private:
        /** The atoms that are perturbed, in the order they appear
         *  in the arrays below
         */
        QList<SireMol::Atom> perturbed_atoms;

        /** The bonds that are perturbed, in the order they appear
         *  in the arrays below
         */
        QList<SireMM::Bond> perturbed_bonds;

        /** The angles that are perturbed, in the order they appear
         *  in the arrays below
         */
        QList<SireMM::Angle> perturbed_angs;

        /** The torsions that are perturbed, in the order they appear
         *  in the arrays below
         */
        QList<SireMM::Dihedral> perturbed_dihs;

        /** The array of parameters for the two end states, aligned
         *  so that they can be morphed via the LambdaLever
         */
        QVector<double> alpha0, alpha1;
        QVector<double> kappa0, kappa1;
        QVector<double> chg0, chg1;
        QVector<double> sig0, sig1;
        QVector<double> eps0, eps1;
        QVector<double> bond_k0, bond_k1;
        QVector<double> bond_r0, bond_r1;
        QVector<double> ang_k0, ang_k1;
        QVector<double> ang_t0, ang_t1;
        QVector<double> tors_k0, tors_k1;
        QVector<qint8> tors_periodicity0, tors_periodicity1;
        QVector<double> tors_phase0, tors_phase1;
        QVector<double> charge_scl0, charge_scl1;
        QVector<double> lj_scl0, lj_scl1;

        /** Flat concatenation of all CMAP grid values (column-major, kJ/mol) for
         *  state 0 and state 1. Grid k occupies cmap_grid_sizes[k]^2 entries. */
        QVector<double> cmap_grid0, cmap_grid1;

        /** The grid dimension N for each CMAP torsion (grid is N x N) */
        QVector<int> cmap_grid_sizes;

        /** Molecule-local 5-atom indices for each CMAP torsion (for REST2 checks) */
        QVector<boost::tuple<qint32, qint32, qint32, qint32, qint32>> cmap_atoms;

        /** The indexes of atoms that become ghosts in the
         *  perturbed state
         */
        QSet<qint32> to_ghost_idxs;

        /** The indexes of atoms that are ghosts in the reference
         *  state and are real in the perturbed state
         */
        QSet<qint32> from_ghost_idxs;

        /** The indicies of the atoms in the exceptions, in exception order */
        QVector<boost::tuple<qint32, qint32>> exception_atoms;

        /** The indicies of the added exceptions - only populated
         *  if this is a peturbable molecule */
        QHash<QString, QVector<boost::tuple<qint32, qint32>>> exception_idxs;

        /** The interacting ghost/ghost pairs that aren't exceptions */
        QVector<boost::tuple<qint32, qint32>> ghost_pair_atoms;

        /** The indicies of each ghost/ghost pair in the non-bonded
         *  and ghost/ghost bond forces */
        QVector<boost::tuple<qint32, qint32>> ghost_pair_idxs;

        /** The exceptions that are normal pairs in either end state, with the
         *  index of each in the exception reaction field force */
        QVector<boost::tuple<qint32, qint32>> rf_exception_idxs;

        /** All of the perturbable constraints - these include the r0 values
         *  for both end states
         */
        QVector<boost::tuple<qint32, qint32, double, double>> perturbable_constraints;

        /** The indicies of the added constraints - this should be equal
         *  to the number of perturbable constraints in the molecule
         */
        QVector<qint32> constraint_idxs;

        /** Whether each dihedral is an improper */
        QVector<bool> is_improper;

        /** Whether each atom is within the REST2 region */
        QVector<bool> is_rest2;

        /** The starting index of the first OpenMM atom in the original Sire system. */
        int start_atom_idx;
    };
}

SIRE_DECLARE_METATYPE(SireOpenMM::PerturbableOpenMMMolecule)

SIRE_EXPOSE_CLASS(SireOpenMM::PerturbableOpenMMMolecule)

SIRE_END_HEADER

#endif
