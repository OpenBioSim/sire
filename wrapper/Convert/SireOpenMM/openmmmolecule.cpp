#include "openmmmolecule.h"
#include "qmmm.h"

#include "SireMol/atomcharges.h"
#include "SireMol/atomcoords.h"
#include "SireMol/atomelements.h"
#include "SireMol/atommasses.h"
#include "SireMol/atomproperty.hpp"
#include "SireMol/atomvelocities.h"
#include "SireMol/bondid.h"
#include "SireMol/bondorder.h"
#include "SireMol/connectivity.h"
#include "SireMol/core.h"
#include "SireMol/moleditor.h"

#include "SireMM/amberparams.h"
#include "SireMM/atomljs.h"
#include "SireMM/selectorbond.h"
#include "SireMM/twoatomfunctions.h"

#include "SireMaths/vector.h"

#include "SireBase/parallel.h"
#include "SireBase/propertylist.h"

#include "SireUnits/units.h"

#include "SireError/errors.h"

#include "tostring.h"

#include <QSet>

#include <QReadWriteLock>

#include <boost/tuple/tuple_comparison.hpp>

#include <QDebug>

using namespace SireOpenMM;
using namespace SireMM;
using namespace SireMol;
using namespace SireBase;

////////
//////// Implementation of OpenMMMolecule
////////

OpenMMMolecule::OpenMMMolecule()
{
}

/** Return whether each atom of 'mol' is a real (non-ghost) QM atom of an
 *  end-states QM engine in the end state given by 'state_map', or an empty
 *  vector if there is no such engine or it has no atoms in this molecule.
 */
static QVector<bool> getMLRealAtoms(const Molecule &mol, int start_atom_idx,
                                    const PropertyMap &map, const PropertyMap &state_map)
{
    if (not map.specified("qm_engine"))
        return QVector<bool>();

    const auto &engine = map["qm_engine"].value().asA<QMEngine>();

    if (not engine.getIsEndStates())
        return QVector<bool>();

    const auto &info = mol.info();
    const int nats = info.nAtoms();

    QVector<bool> is_qm(nats, false);
    bool has_qm = false;

    for (const auto atom : engine.getAtoms())
    {
        const int idx = atom - start_atom_idx;

        if (idx >= 0 and idx < nats)
        {
            is_qm[idx] = true;
            has_qm = true;
        }
    }

    if (not has_qm)
        return QVector<bool>();

    const auto &elements = mol.property(state_map["element"]).asA<AtomElements>();

    QVector<bool> is_real(nats, false);

    for (int i = 0; i < nats; ++i)
    {
        is_real[i] = is_qm[i] and elements.at(info.cgAtomIdx(AtomIdx(i))).nProtons() > 0;
    }

    return is_real;
}

OpenMMMolecule::OpenMMMolecule(const Molecule &mol,
                               int start_atom_idx,
                               const PropertyMap &map)
{
    molinfo = mol.info();
    number = mol.number();

    // store the starting index of the atoms in the OpenMM system
    this->start_atom_idx = start_atom_idx;

    if (molinfo.nAtoms() == 0)
    {
        // nothing to extract
        molinfo = MoleculeInfo();
        return;
    }

    // Set up virtual site properties

    bool is_perturbable = false;
    bool swap_end_states = false;

    if (mol.hasProperty(map["is_perturbable"]))
    {
        is_perturbable = mol.property(map["is_perturbable"]).asABoolean();

        if (map.specified("swap_end_states"))
        {
            swap_end_states = map["swap_end_states"].value().asABoolean();
        }
    }

    if (is_perturbable)
    {
        ffinfo = mol.property(map["forcefield0"]).asA<MMDetail>();
    }
    else
    {
        ffinfo = mol.property(map["forcefield"]).asA<MMDetail>();
    }

    if (mol.hasProperty("n_virtual_sites") and mol.property("n_virtual_sites").asAnInteger() > 0)
    {
        this->has_vs = true;
        this->vs_parents = mol.property("parents").asA<SireBase::Properties>();
        this->vs_properties = mol.property("virtual_sites").asA<SireBase::Properties>();
        this->n_vs = mol.property("n_virtual_sites").asAnInteger();
        if (is_perturbable)
        {
            this->vs_charges = mol.property("vs_charges0").asAnArray();
        }
        else
        {
            this->vs_charges = mol.property("vs_charges").asAnArray();
        }
    }
    else
    {
        this->has_vs = false;
    }

    if (map.specified("constraint"))
    {
        const auto c = map["constraint"].source().toLower().simplified().replace("_", "-");

        if (c == "none")
        {
            constraint_type = CONSTRAIN_NONE;
        }
        else if (c == "h-bonds")
        {
            constraint_type = CONSTRAIN_HBONDS;
        }
        else if (c == "h-bonds-not-perturbed")
        {
            constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "h-bonds-not-heavy-perturbed")
        {
            constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "h-bonds-h-angles")
        {
            constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_HANGLES;
        }
        else if (c == "h-bonds-h-angles-not-perturbed")
        {
            constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "h-bonds-h-angles-not-heavy-perturbed")
        {
            constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "bonds")
        {
            constraint_type = CONSTRAIN_BONDS;
        }
        else if (c == "bonds-not-perturbed")
        {
            constraint_type = CONSTRAIN_BONDS | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "bonds-not-heavy-perturbed")
        {
            constraint_type = CONSTRAIN_BONDS | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "bonds-h-angles")
        {
            constraint_type = CONSTRAIN_BONDS | CONSTRAIN_HANGLES;
        }
        else if (c == "bonds-h-angles-not-perturbed")
        {
            constraint_type = CONSTRAIN_BONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "bonds-h-angles-not-heavy-perturbed")
        {
            constraint_type = CONSTRAIN_BONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "auto-bonds")
        {
            constraint_type = CONSTRAIN_AUTO_BONDS;
        }
        else
        {
            throw SireError::invalid_key(QObject::tr(
                                             "Unrecognised constraint type '%1'. Valid values are "
                                             "'none', 'auto-bonds', 'h-bonds', "
                                             "'h-bonds-not-perturbed', 'h-bonds-not-heavy-perturbed', "
                                             "'h-bonds-h-angles-not-perturbed', 'h-bonds-h-angles-not-heavy-perturbed' "
                                             "'bonds', 'bonds-not-perturbed', 'bonds-not-heavy-perturbed', "
                                             "'bonds-h-angles', 'bonds-h-angles-not-perturbed' or "
                                             "'bonds-h-angles-not-heavy-perturbed'.")
                                             .arg(c),
                                         CODELOC);
        }
    }
    else
    {
        constraint_type = CONSTRAIN_NONE;
    }

    if (map.specified("perturbable_constraint"))
    {
        const auto c = map["perturbable_constraint"].source().toLower().simplified().replace("_", "-");

        if (c == "none")
        {
            perturbable_constraint_type = CONSTRAIN_NONE;
        }
        else if (c == "h-bonds")
        {
            perturbable_constraint_type = CONSTRAIN_HBONDS;
        }
        else if (c == "h-bonds-not-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "h-bonds-not-heavy-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "h-bonds-h-angles")
        {
            perturbable_constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_HANGLES;
        }
        else if (c == "h-bonds-h-angles-not-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "h-bonds-h-angles-not-heavy-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_HBONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "bonds")
        {
            perturbable_constraint_type = CONSTRAIN_BONDS;
        }
        else if (c == "bonds-not-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_BONDS | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "bonds-not-heavy-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_BONDS | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "bonds-h-angles")
        {
            perturbable_constraint_type = CONSTRAIN_BONDS | CONSTRAIN_HANGLES;
        }
        else if (c == "bonds-h-angles-not-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_BONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_PERTURBED;
        }
        else if (c == "bonds-h-angles-not-heavy-perturbed")
        {
            perturbable_constraint_type = CONSTRAIN_BONDS | CONSTRAIN_HANGLES | CONSTRAIN_NOT_HEAVY_PERTURBED;
        }
        else if (c == "auto-bonds")
        {
            perturbable_constraint_type = CONSTRAIN_AUTO_BONDS;
        }
        else
        {
            throw SireError::invalid_key(QObject::tr(
                                             "Unrecognised perturbable constraint type '%1'. Valid values are "
                                             "'none', 'auto-bonds', 'h-bonds', "
                                             "'h-bonds-not-perturbed', 'h-bonds-not-heavy-perturbed', "
                                             "'h-bonds-h-angles-not-perturbed', 'h-bonds-h-angles-not-heavy-perturbed' "
                                             "'bonds', 'bonds-not-perturbed', 'bonds-not-heavy-perturbed', "
                                             "'bonds-h-angles', 'bonds-h-angles-not-perturbed' or "
                                             "'bonds-h-angles-not-heavy-perturbed'.")
                                             .arg(c),
                                         CODELOC);
        }
    }
    else
    {
        perturbable_constraint_type = constraint_type;
    }

    if (ffinfo.isAmberStyle())
    {
        if (is_perturbable)
        {
            // update the map to find the lambda=0 properties
            // Note that we don't use the coordinates0 or coordinates1
            // properties, because we need to build the molecule from
            // its current coordinates (which should represent the
            // current lambda state)
            QStringList props = {"LJ", "ambertype", "angle", "atomtype",
                                 "bond", "charge", "cmap",
                                 "dihedral", "element", "forcefield",
                                 "gb_radii", "gb_screening", "improper",
                                 "intrascale", "mass", "name",
                                 "parameters", "treechain", "vs_charges"};

            // we can't specialise these globally in case other molecules
            // are not of amber type
            auto map0 = map.addSuffix("0", props);
            auto map1 = map.addSuffix("1", props);

            if (swap_end_states)
            {
                std::swap(map0, map1);
            }

            // Read ring-breaking/making bond pairs from molecule properties,
            // swapping them if end states are inverted so that the members
            // always reflect the λ=0/λ=1 convention of the (possibly swapped)
            // end states.
            auto read_ring_pairs = [&](const QString &prop_name)
            {
                QVector<QPair<qint32, qint32>> pairs;
                if (mol.hasProperty(prop_name))
                {
                    const auto &flat = mol.property(prop_name)
                                           .asA<SireBase::IntegerArrayProperty>()
                                           .toVector();
                    pairs.reserve(flat.count() / 2);
                    for (int k = 0; k + 1 < flat.count(); k += 2)
                        pairs.append(QPair<qint32, qint32>(flat[k], flat[k + 1]));
                }
                return pairs;
            };

            if (swap_end_states)
            {
                this->ring_breaking_pairs = read_ring_pairs("ring_making_bonds");
                this->ring_making_pairs = read_ring_pairs("ring_breaking_bonds");
            }
            else
            {
                this->ring_breaking_pairs = read_ring_pairs("ring_breaking_bonds");
                this->ring_making_pairs = read_ring_pairs("ring_making_bonds");
            }

            // save this perturbable map - this will help us set
            // new properties from the results of dynamics, e.g.
            // updating coordinates after minimisation
            perturtable_map = map0;

            bool ignore_perturbations = false;

            if (map.specified("ignore_perturbations"))
            {
                ignore_perturbations = map["ignore_perturbations"].value().asABoolean();
            }

            // extract the parameters in amber format - this should work,
            // as the 'forcefield' property has promised that this is
            // an amber-style molecule
            const auto params = SireMM::AmberParams(mol, map0);

            if (ignore_perturbations)
            {
                const auto params = SireMM::AmberParams(mol, map0);
                this->constructFromAmber(mol, params, params, map0, false);
            }
            else
            {
                const auto params1 = SireMM::AmberParams(mol, map1);

                const auto ml_real_atoms0 = getMLRealAtoms(mol, start_atom_idx, map, map0);
                const auto ml_real_atoms1 = getMLRealAtoms(mol, start_atom_idx, map, map1);

                perturbed.reset(new OpenMMMolecule(*this));
                perturbed->ml_real_atoms = ml_real_atoms1;
                perturbed->constructFromAmber(mol, params1, params, map1, true);

                this->ml_real_atoms = ml_real_atoms0;
                this->constructFromAmber(mol, params, params1, map0, true);

                this->alignInternals(map);
            }
        }
        else
        {
            const auto params = SireMM::AmberParams(mol, map);
            this->constructFromAmber(mol, params, params, map, false);
        }
    }
    else
    {
        throw SireError::unsupported(QObject::tr(
                                         "We currently only support creating OpenMM molecules from "
                                         "molecules that have been parameterised using Amber-style "
                                         "forcefields. The molecule %1 has been parameterised using "
                                         "the forcefield %2.")
                                         .arg(mol.toString())
                                         .arg(ffinfo.toString()),
                                     CODELOC);
    }
}

OpenMMMolecule::~OpenMMMolecule()
{
}

bool OpenMMMolecule::operator==(const OpenMMMolecule &other) const
{
    return this == &other;
}

bool OpenMMMolecule::operator!=(const OpenMMMolecule &other) const
{
    return not this->operator==(other);
}

bool OpenMMMolecule::isPerturbable() const
{
    return perturbed.get() != 0;
}

bool OpenMMMolecule::isGhostAtom(int atom) const
{
    return from_ghost_idxs.contains(atom) or to_ghost_idxs.contains(atom);
}

OpenMM::Vec3 to_vec3(const SireMaths::Vector &coords)
{
    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);

    return OpenMM::Vec3(internal_to_nm * coords.x(),
                        internal_to_nm * coords.y(),
                        internal_to_nm * coords.z());
}

OpenMM::Vec3 to_vec3(const SireMol::Velocity3D &vel)
{
    return OpenMM::Vec3(vel.x().to(SireUnits::nanometers_per_ps),
                        vel.y().to(SireUnits::nanometers_per_ps),
                        vel.z().to(SireUnits::nanometers_per_ps));
}

inline qint64 to_pair(qint64 x, qint64 y)
{
    if (y < x)
        return to_pair(y, x);
    else
        return x << 32 | y & 0x00000000FFFFFFFF;
}

boost::tuple<int, int, double, double, double> OpenMMMolecule::getException(
    int atom0, int atom1, int start_index, double coul_14_scl, double lj_14_scl) const
{
    double charge = 0.0;
    double sigma = 0.0;
    double epsilon = 0.0;

    if (coul_14_scl != 0 or lj_14_scl != 0)
    {
        if (atom0 < 0 or atom0 >= cljs.count() or atom1 < 0 or atom1 >= cljs.count())
            throw SireError::invalid_index(QObject::tr(
                                               "Cannot get CLJ parameters for atom %1 or atom %2.")
                                               .arg(atom0)
                                               .arg(atom1),
                                           CODELOC);

        const auto &clj0 = cljs.constData()[atom0];
        const auto &clj1 = cljs.constData()[atom1];

        charge = coul_14_scl * boost::get<0>(clj0) * boost::get<0>(clj1);
        sigma = 0.5 * (boost::get<1>(clj0) + boost::get<1>(clj1));
        epsilon = lj_14_scl * std::sqrt(boost::get<2>(clj0) * boost::get<2>(clj1));
    }

    if (this->isPerturbable() and charge == 0 and std::abs(epsilon) < 1e-9)
    {
        // openmm tries to optimise away zero parameters - this is an issue
        // as perturbation requires that we don't remove them!
        // If we don't do this, then we get a
        // "updateParametersInContext: The set of non-excluded exceptions has changed"
        /// exception when we update parameters in context
        sigma = 1e-9;
        epsilon = 1e-9;
    }
    else if (sigma == 0)
    {
        // make sure we never have zero sigma values - this is a null parameter
        sigma = 1;
        epsilon = 0;
    }

    return boost::make_tuple(atom0 + start_index,
                             atom1 + start_index,
                             charge, sigma, epsilon);
}

/** Return closest constraint length to 'length' based on what
 *  we have seen before and the constraint_length_tolerance
 */
double getSharedConstraintLength(double length)
{
    // distance below which constraints are considered to be equal (e.g. to
    // r0 or to another angle - units in nanometers)
    const double constraint_length_tolerance = 0.005;

    // is this close to a O-H bond length of water?
    if (std::abs(length - 0.09572) < constraint_length_tolerance)
    {
        return 0.09572;
    }

    static QVector<double> angle_constraint_lengths;
    static QReadWriteLock l;

    // most of the time we expect a hit, so a read lock is ok
    QReadLocker locker(&l);

    // is this close to any of the existing angle constraints?
    for (const auto &cl : angle_constraint_lengths)
    {
        if (std::abs(cl - length) < constraint_length_tolerance)
        {
            // this is close enough to an existing constraint
            // so we will use that instead
            return cl;
        }
    }

    locker.unlock();

    // ok, we didn't find it - we should append it to the list
    // unless another thread has got here first
    QWriteLocker locker2(&l);

    for (const auto &cl : angle_constraint_lengths)
    {
        if (std::abs(cl - length) < constraint_length_tolerance)
        {
            // this is close enough to an existing constraint
            // so we will use that instead
            return cl;
        }
    }

    // this is a new constraint, so add it to the list
    angle_constraint_lengths.append(length);

    return length;
}

void OpenMMMolecule::constructFromAmber(const Molecule &mol,
                                        const AmberParams &params,
                                        const AmberParams &params1,
                                        const PropertyMap &map,
                                        bool is_perturbable)
{
    const auto &moldata = mol.data();
    atoms = mol.atoms();
    const int nats = atoms.count();

    // Create the REST2 region mask.
    if (mol.hasProperty("is_rest2"))
    {
        const auto &is_rest2_prop = moldata.property("is_rest2").asA<SireBase::IntegerArrayProperty>();
        for (int i = 0; i < nats; ++i)
        {
            is_rest2.append(is_rest2_prop.at(i) == 1);
        }
    }
    else
    {
        is_rest2 = QVector<bool>(nats, true);
    }

    // Virtual sites are appended as extra particles after the atoms, so the
    // mask must cover them too. Each virtual site inherits the REST2 flag of
    // its parent atom.
    if (this->has_vs)
    {
        is_rest2.resize(nats + this->n_vs);

        for (int i = 0; i < nats; ++i)
        {
            auto atom_vs = this->vs_parents.property(std::to_string(i).c_str()).asAnArray();

            for (int vs = 0; vs < atom_vs.size(); ++vs)
            {
                is_rest2[nats + atom_vs.at(vs).asAnInteger()] = is_rest2[i];
            }
        }
    }

    if (nats <= 0)
    {
        return;
    }

    // look up the CGAtomIdx of each atom - this is because we
    // will use AtomIdx for the ordering and atom identifiers
    auto idx_to_cgatomidx = QVector<SireMol::CGAtomIdx>(nats);
    auto idx_to_cgatomidx_data = idx_to_cgatomidx.data();

    for (int i = 0; i < nats; ++i)
    {
        idx_to_cgatomidx_data[i] = molinfo.cgAtomIdx(SireMol::AtomIdx(i));
    }

    // extract the coordinates and convert to OpenMM units
    const auto &c = moldata.property(map["coordinates"]).asA<SireMol::AtomCoords>();

    this->coords = QVector<OpenMM::Vec3>(nats, OpenMM::Vec3(0, 0, 0));
    auto coords_data = coords.data();

    for (int i = 0; i < nats; ++i)
    {
        coords_data[i] = to_vec3(c.at(idx_to_cgatomidx_data[i]));
    }

    // extract the velocities and convert to OpenMM units
    const auto vels_prop = map["velocities"];
    vels = QVector<OpenMM::Vec3>(nats, OpenMM::Vec3(0, 0, 0));

    if (moldata.hasProperty(vels_prop))
    {
        const auto &v = moldata.property(vels_prop).asA<SireMol::AtomVelocities>();
        auto vels_data = vels.data();

        for (int i = 0; i < nats; ++i)
        {
            vels_data[i] = to_vec3(v.at(idx_to_cgatomidx_data[i]));
        }
    }

    // extract the masses and convert to OpenMM units
    const auto params_masses = params.masses();

    this->masses = QVector<double>(nats, 0.0);

    auto masses_data = masses.data();

    const auto &elements = params.elements();
    const auto &ambertypes = params.amberTypes();

    bool check_for_h_by_mass = true;

    if (map.specified("check_for_h_by_mass"))
    {
        check_for_h_by_mass = map["check_for_h_by_mass"].value().asABoolean();
    }

    bool check_for_h_by_max_mass = true;

    if (map.specified("check_for_h_by_max_mass"))
    {
        check_for_h_by_max_mass = map["check_for_h_by_max_mass"].value().asABoolean();
    }

    double max_h_mass = 3.5;

    if (map.specified("max_h_mass"))
    {
        max_h_mass = map["max_h_mass"].value().asADouble();
    }

    bool check_for_h_by_element = true;

    if (map.specified("check_for_h_by_element"))
    {
        check_for_h_by_element = map["check_for_h_by_element"].value().asABoolean();
    }

    bool check_for_h_by_ambertype = true;

    if (map.specified("check_for_h_by_ambertype"))
    {
        check_for_h_by_ambertype = map["check_for_h_by_ambertype"].value().asABoolean();
    }

    if (is_perturbable)
    {
        const auto params1_masses = params1.masses();

        const auto &elements1 = params1.elements();
        const auto &ambertypes1 = params1.amberTypes();

        bool ghosts_are_light = false;

        if (map.specified("ghosts_are_light"))
        {
            ghosts_are_light = map["ghosts_are_light"].value().asABoolean();
        }

        for (int i = 0; i < nats; ++i)
        {
            const auto cgatomidx = idx_to_cgatomidx_data[i];

            // use the largest mass of the perturbing atoms
            const double mass0 = params_masses.at(cgatomidx).to(SireUnits::g_per_mol);
            const double mass1 = params1_masses.at(cgatomidx).to(SireUnits::g_per_mol);

            const bool mass0_is_light = (mass0 >= 1) and (mass0 < max_h_mass);
            const bool mass1_is_light = (mass1 >= 1) and (mass1 < max_h_mass);

            double mass = std::max(mass0, mass1);

            if (mass < 0.05)
            {
                mass = 0.0;
            }

            if (mass < 1)
            {
                // this must be a ghost in both end states?
                light_atoms.insert(i);
            }
            else if (check_for_h_by_max_mass and mass < max_h_mass)
            {
                // the maximum mass is less than max_h_mass, so this is a H
                light_atoms.insert(i);
            }
            else if (check_for_h_by_mass and (mass0_is_light or mass1_is_light))
            {
                // one of the atoms is H or He
                light_atoms.insert(i);
            }
            else if (check_for_h_by_element and
                     (elements.at(cgatomidx).nProtons() == 1 or
                      elements1.at(cgatomidx).nProtons() == 1))
            {
                // one of the atoms is H
                light_atoms.insert(i);
            }
            else if (check_for_h_by_ambertype and
                     (ambertypes.at(cgatomidx).toLower().startsWith("h") or
                      ambertypes1.at(cgatomidx).toLower().startsWith("h")))
            {
                // one of the atoms has a H? amber type
                light_atoms.insert(i);
            }

            masses_data[i] = mass;

            // the user wants to treat ghost atoms as light atoms
            if (ghosts_are_light)
            {
                const auto charge0 = params.charges().at(cgatomidx);
                const auto charge1 = params1.charges().at(cgatomidx);
                const auto lj0 = params.ljs().at(cgatomidx);
                const auto lj1 = params1.ljs().at(cgatomidx);

                // this is a ghost atom
                if ((charge0 == 0 and lj0.epsilon().value() == 0) or
                    (charge1 == 0 and lj1.epsilon().value() == 0))
                {
                    light_atoms.insert(i);
                }
            }
        }
    }
    else
    {
        for (int i = 0; i < nats; ++i)
        {
            double mass = params_masses.at(idx_to_cgatomidx_data[i]).to(SireUnits::g_per_mol);

            if (mass < 0.05)
            {
                mass = 0.0;
            }

            if (mass < 1)
            {
                // this must be a ghost
                light_atoms.insert(i);
            }
            else if (check_for_h_by_max_mass and mass < max_h_mass)
            {
                // the maximum mass is less than max_h_mass, so this is a H
                light_atoms.insert(i);
            }
            else if (check_for_h_by_mass and (mass >= 1 and mass < max_h_mass))
            {
                // one of the atoms is H or He
                light_atoms.insert(i);
            }
            else if (check_for_h_by_element and elements.at(idx_to_cgatomidx_data[i]).nProtons() == 1)
            {
                light_atoms.insert(i);
            }
            else if (check_for_h_by_ambertype and ambertypes.at(idx_to_cgatomidx_data[i]).toLower().startsWith("h"))
            {
                light_atoms.insert(i);
            }

            masses_data[i] = mass;
        }
    }

    // extract the charges and LJ parameters and convert to OpenMM units
    const auto params_charges = params.charges();
    const auto params_ljs = params.ljs();

    int n_params = nats;
    if (this->has_vs)
    {
        n_params += this->n_vs;
    }
    this->cljs = QVector<boost::tuple<double, double, double>>(n_params, boost::make_tuple(0.0, 0.0, 0.0));

    auto cljs_data = cljs.data();

    for (int i = 0; i < nats; ++i)
    {
        const auto &cgatomidx = idx_to_cgatomidx_data[i];

        const double chg = params_charges.at(idx_to_cgatomidx_data[i]).to(SireUnits::mod_electron);

        const auto &lj = params_ljs.at(idx_to_cgatomidx_data[i]);
        double sig = lj.sigma().to(SireUnits::nanometer);
        double eps = lj.epsilon().to(SireUnits::kJ_per_mol);

        if (sig == 0)
        {
            // this must be a null parameter
            // Using eps=0 sig=1 causes instability though (NaN errors)
            // so we will set sig=1e-9. This seems to be more stable
            eps = 0;
            sig = 1e-9;
        }
        else if (std::abs(sig) < 1e-9)
        {
            sig = 1e-9;
        }

        cljs_data[i] = boost::make_tuple(chg, sig, eps);
    }

    if (this->has_vs)
    {
        auto vs_charges = mol.property(map["vs_charges"]).asAnArray();
        for (int vs = 0; vs < this->n_vs; ++vs)
        {
            double chg = vs_charges.at(vs).asADouble();
            double sig = 1e-9;
            double eps = 0.0;

            cljs_data[nats + vs] = boost::make_tuple(chg, sig, eps);
        }
    }

    this->bond_params.clear();
    this->constraints.clear();
    this->perturbable_constraints.clear();

    // initialise all atoms as being unbonded
    this->unbonded_atoms.reserve(nats);

    for (int i = 0; i < nats; ++i)
    {
        this->unbonded_atoms.insert(i);
    }

    // Detect virtual site (extra point) atoms by name.
    // Only 4- and 5-atom molecules can have EP atoms (TIP4P, OPC, TIP5P).
    // Supported names: AMBER EPW / EP1 / EP2, GROMACS MW / LP1 / LP2.
    // We remove them from unbonded_atoms so that buildExceptions does
    // not try to add an erroneous constraint for them.
    static const QSet<QString> vsite_names = {"EPW", "EP1", "EP2", "MW", "LP1", "LP2"};

    QSet<int> vsite_idxs;

    if (nats == 4 or nats == 5)
    {
        for (int i = 0; i < nats; ++i)
        {
            if (masses_data[i] < 0.05 and
                vsite_names.contains(mol.atom(SireMol::AtomIdx(i)).name().value()))
            {
                vsite_idxs.insert(i);
                unbonded_atoms.remove(i);
            }
        }
    }

    // now the bonds
    const double bond_k_to_openmm = 2.0 * (SireUnits::kcal_per_mol / (SireUnits::angstrom * SireUnits::angstrom)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer * SireUnits::nanometer));
    const double bond_r0_to_openmm = SireUnits::angstrom.to(SireUnits::nanometer);

    QSet<qint64> constrained_pairs;

    bool include_constrained_energies = true;

    if (map.specified("include_constrained_energies"))
    {
        include_constrained_energies = map["include_constrained_energies"].value().asABoolean();
    }

    bool dynamic_constraints = true;

    if (map.specified("dynamic_constraints"))
    {
        dynamic_constraints = map["dynamic_constraints"].value().asABoolean();
    }

    double auto_constraints_factor = 10.0;

    if (map.specified("auto_constraints_factor"))
    {
        auto_constraints_factor = map["auto_constraints_factor"].value().asADouble();

        if (auto_constraints_factor < 1)
        {
            auto_constraints_factor = 1;
        }
        else if (auto_constraints_factor > 1e6)
        {
            auto_constraints_factor = 1e6;
        }
    }

    double timestep_in_fs = 2.0;

    if (map.specified("timestep_in_fs"))
    {
        timestep_in_fs = map["timestep_in_fs"].value().asADouble();

        if (timestep_in_fs < 1.0)
        {
            timestep_in_fs = 1.0;
        }
        else if (timestep_in_fs > 100)
        {
            timestep_in_fs = 100;
        }
    }

    auto bonds = params.bonds();

    // Only merges that break or form bonds have a connectivity for each end state.
    const auto connectivity_prop = map["connectivity"].source();
    const bool has_end_state_connectivity = is_perturbable and
                                            mol.hasProperty(connectivity_prop + "0") and
                                            mol.hasProperty(connectivity_prop + "1");

    Connectivity connectivity0, connectivity1;

    if (has_end_state_connectivity)
    {
        connectivity0 = mol.property(connectivity_prop + "0").asA<Connectivity>();
        connectivity1 = mol.property(connectivity_prop + "1").asA<Connectivity>();
    }

    if (is_perturbable)
    {
        // add in any bonds that exist only in the other state
        // - use the same r0 but set k to 0
        for (auto it = params1.bonds().constBegin();
             it != params1.bonds().constEnd();
             ++it)
        {
            if (not bonds.contains(it.key()))
            {
                bonds.insert(it.key(), QPair<AmberBond, bool>(AmberBond(0.0, it.value().first.r0()),
                                                              it.value().second));
            }
        }
    }

    for (auto it = bonds.constBegin();
         it != bonds.constEnd();
         ++it)
    {
        const auto bondid = it.key().map(molinfo);
        const auto &bondparam = it.value().first;

        int atom0 = bondid.get<0>().value();
        int atom1 = bondid.get<1>().value();

        if (atom0 > atom1)
            std::swap(atom0, atom1);

        // Skip bonds involving virtual site atoms: their positions are
        // determined by OpenMM's VirtualSite machinery, not a HarmonicBondForce.
        if (vsite_idxs.contains(atom0) or vsite_idxs.contains(atom1))
            continue;

        double k = bondparam.k() * bond_k_to_openmm;
        const double r0 = bondparam.r0() * bond_r0_to_openmm;
        double r0_1 = r0;

        if (k != 0)
        {
            this->unbonded_atoms.remove(atom0);
            this->unbonded_atoms.remove(atom1);
        }

        const bool has_light_atom = (light_atoms.contains(atom0) or light_atoms.contains(atom1));
        const bool has_massless_atom = masses_data[atom0] < 0.5 or masses_data[atom1] < 0.5;

        auto this_constraint_type = constraint_type;

        if (is_perturbable)
        {
            this_constraint_type = perturbable_constraint_type;
        }

        bool bond_is_not_constrained = true;
        bool should_constrain_bond = false;

        // Whether the bond's own k/r0 change between end states.
        bool bond_is_perturbing = false;

        // Whether the bond exists at only one end state, i.e. it is broken or formed.
        bool bond_is_broken_or_formed = false;

        if (is_perturbable)
        {
            const auto bondparam1 = params1.bonds().value(it.key()).first;

            double k_1 = bondparam1.k() * bond_k_to_openmm;
            r0_1 = bondparam1.r0() * bond_r0_to_openmm;

            if (r0_1 == 0)
            {
                // we cannot shrink the bond to 0 - this must be
                // a bond that is disappearing - we should simply
                // keep it the same length
                r0_1 = r0;
            }

            bond_is_perturbing = (std::abs(k_1 - k) > 1e-3 or std::abs(r0_1 - r0) > 1e-3);
            // A zero k at one end state isn't enough, e.g. bonds between ML atoms.
            bond_is_broken_or_formed = has_end_state_connectivity and
                                       (connectivity0.areBonded(AtomIdx(atom0), AtomIdx(atom1)) !=
                                        connectivity1.areBonded(AtomIdx(atom0), AtomIdx(atom1)));
        }

        // The QM force provides the energy of bonds between real QM atoms, so
        // these only keep their r0 for constraints.
        if (not ml_real_atoms.isEmpty() and ml_real_atoms[atom0] and ml_real_atoms[atom1])
        {
            k = 0;
        }

        if (this_constraint_type == CONSTRAIN_AUTO_BONDS)
        {
            // constrain the bond if its predicted vibrational frequency is less than
            // 10 times the simulation timestep
            const double mass0 = masses_data[atom0];
            const double mass1 = masses_data[atom1];

            // masses in g mol-1 - this converts the reduced mass to kg
            const static double mass_to_reduced_mass = 0.001 / SireUnits::mole.value();
            const double reduced_mass_in_kg = ((mass0 * mass1) / (mass0 + mass1)) * mass_to_reduced_mass;

            // k in kJ mol-1 nm-2 - this converts to J m-2
            const static double k_to_J_m2 = 4184 * 1e20 / SireUnits::mole.value();
            const double k_in_J_m2 = bondparam.k() * k_to_J_m2;

            // vibrational period in femtoseconds
            const double vibrational_period = 2e15 * SireMaths::pi * std::sqrt(reduced_mass_in_kg / k_in_J_m2);

            should_constrain_bond = vibrational_period < auto_constraints_factor * timestep_in_fs;
        }
        else if ((not has_massless_atom) and ((this_constraint_type & CONSTRAIN_BONDS) or
                                              (has_light_atom and (this_constraint_type & CONSTRAIN_HBONDS))))
        {
            should_constrain_bond = true;

            if (is_perturbable and bond_is_perturbing)
            {
                // we need to check against the "NOT_PERTURBED"-style constraints
                if (this_constraint_type & CONSTRAIN_NOT_PERTURBED)
                {
                    // DO NOT CONSTRAIN any perturbing bonds
                    should_constrain_bond = false;
                }
                else if (this_constraint_type & CONSTRAIN_NOT_HEAVY_PERTURBED)
                {
                    // DO NOT CONSTRAIN any perturbing bonds that DON'T contain hydrogen
                    should_constrain_bond = has_light_atom;
                }
                else
                {
                    // DO CONSTRAIN any perturbing bonds - we only don't constrain
                    // perturbing bonds if we have one of the "NOT_PERTURBED" constraints
                    should_constrain_bond = true;
                }
            }
        }

        // Never constrain a bond that is absent at one end state, since its atoms
        // are unbonded there.
        if (bond_is_broken_or_formed)
        {
            should_constrain_bond = false;
        }

        if (should_constrain_bond)
        {
            if (dynamic_constraints and (std::abs(r0 - r0_1) > 1e-4)) // match to somd1
            {
                // this is a dynamic constraint that should change with lambda
                this->perturbable_constraints.append(boost::make_tuple(atom0, atom1, r0, r0_1));
            }
            else
            {
                // use the r0 for the bond
                this->constraints.append(boost::make_tuple(atom0, atom1, r0));
            }

            constrained_pairs.insert(to_pair(atom0, atom1));
            bond_is_not_constrained = false;
        }

        if (include_constrained_energies or bond_is_not_constrained)
        {
            this->bond_params.append(boost::make_tuple(atom0, atom1, r0, k));
        }
    }

    // now the angles
    const double angle_k_to_openmm = 2.0 * (SireUnits::kcal_per_mol).to(SireUnits::kJ_per_mol);

    ang_params.clear();

    auto angles = params.angles();

    if (is_perturbable)
    {
        // add in any angles that exist only in the other state
        // - use the same theta0 but set k to 0
        for (auto it = params1.angles().constBegin();
             it != params1.angles().constEnd();
             ++it)
        {
            if (not angles.contains(it.key()))
            {
                angles.insert(it.key(), QPair<AmberAngle, bool>(AmberAngle(0.0, it.value().first.theta0()),
                                                                it.value().second));
            }
        }
    }

    for (auto it = angles.constBegin();
         it != angles.constEnd();
         ++it)
    {
        const auto angid = it.key().map(molinfo);
        const auto &angparam = it.value().first;

        int atom0 = angid.get<0>().value();
        int atom1 = angid.get<1>().value();
        int atom2 = angid.get<2>().value();

        if (atom0 > atom2)
            std::swap(atom0, atom2);

        // Skip angles involving virtual site atoms.
        if (vsite_idxs.contains(atom0) or vsite_idxs.contains(atom1) or vsite_idxs.contains(atom2))
            continue;

        const double k = angparam.k() * angle_k_to_openmm;
        const double theta0 = angparam.theta0(); // already in radians

        const bool is_h_x_h = light_atoms.contains(atom0) and light_atoms.contains(atom2);
        const bool has_light_atom = is_h_x_h or light_atoms.contains(atom1);

        const auto key = to_pair(atom0, atom2);

        bool angle_is_not_constrained = true;

        if (not constrained_pairs.contains(key))
        {
            auto this_constraint_type = constraint_type;

            if (is_perturbable)
            {
                this_constraint_type = perturbable_constraint_type;
            }

            // only include the angle X-y-Z if X-Z are not already constrained
            if ((this_constraint_type & CONSTRAIN_HANGLES) and is_h_x_h)
            {
                bool should_constrain_angle = true;
                double theta0_1 = theta0;

                if (is_perturbable)
                {
                    // we need to see if this angle is being perturbed - if so, then don't constraint
                    auto angparam1 = params1.angles().value(it.key());

                    double k_1 = angparam.k() * angle_k_to_openmm;
                    theta0_1 = angparam.theta0();

                    if (theta0_1 == 0)
                    {
                        // we cannot shrink the angle to 0 - this must be
                        // an angle that is disappearing - we should simply
                        // keep it the same angle
                        theta0_1 = theta0;
                    }

                    if (std::abs(k_1 - k) > 1e-3 or std::abs(theta0_1 - theta0) > 1e-3)
                    {
                        // this angle perturbs
                        if (this_constraint_type & CONSTRAIN_NOT_PERTURBED)
                        {
                            // don't constrain a perturbing angle
                            should_constrain_angle = false;
                        }
                        else if ((this_constraint_type & CONSTRAIN_NOT_HEAVY_PERTURBED) and has_light_atom)
                        {
                            // constrain a perturbing angle involving hydrogen
                            should_constrain_angle = true;
                        }
                    }
                }

                if (should_constrain_angle)
                {
                    if (dynamic_constraints and (theta0_1 != theta0))
                    {
                        throw SireError::incomplete_code(QObject::tr(
                                                             "Dynamic constraints for angles are not yet implemented. "
                                                             "Either switch off dynamics constraints, or don't constrain "
                                                             "angles. If you want dynamic angle constraint support to "
                                                             "be added to sire then please raise a feature request issue "
                                                             "following the instructions at https://sire.openbiosim.org"),
                                                         CODELOC);
                    }

                    const auto delta = coords[atom2] - coords[atom0];
                    auto constraint_length = std::sqrt((delta[0] * delta[0]) +
                                                       (delta[1] * delta[1]) +
                                                       (delta[2] * delta[2]));

                    // we can speed up OpenMM by making sure that constraints are
                    // equal if they operate on similar molecules (e.g. all water
                    // constraints are the same. We will check for this if this is
                    // a non-perturbable small molecule
                    if (mol.nAtoms() < 10 and not is_perturbable)
                    {
                        constraint_length = getSharedConstraintLength(constraint_length);
                    }

                    constraints.append(boost::make_tuple(atom0, atom2,
                                                         constraint_length));
                    constrained_pairs.insert(key);
                    angle_is_not_constrained = false;
                }
            }
        }
        else
            angle_is_not_constrained = false;

        if (include_constrained_energies or angle_is_not_constrained)
            ang_params.append(boost::make_tuple(atom0, atom1, atom2,
                                                theta0, k));
    }

    // now the dihedrals
    const double dihedral_k_to_openmm = (SireUnits::kcal_per_mol).to(SireUnits::kJ_per_mol);

    dih_params.clear();
    is_improper.clear();

    for (auto it = params.dihedrals().constBegin();
         it != params.dihedrals().constEnd();
         ++it)
    {
        const auto dihid = it.key().map(molinfo);
        const auto &dihparam = it.value().first;

        int atom0 = dihid.get<0>().value();
        int atom1 = dihid.get<1>().value();
        int atom2 = dihid.get<2>().value();
        int atom3 = dihid.get<3>().value();

        if (atom0 > atom3)
        {
            std::swap(atom0, atom3);
            std::swap(atom1, atom2);
        }

        for (const auto &term : dihparam.terms())
        {
            const double v = term.k() * dihedral_k_to_openmm;
            const double phase = term.phase();                      // already in radians
            const int periodicity = std::round(term.periodicity()); // this is just an integer

            if (periodicity > 0)
            {
                dih_params.append(boost::make_tuple(atom0, atom1,
                                                    atom2, atom3,
                                                    periodicity, phase, v));
                is_improper.append(false);
            }
            else if (periodicity == 0 and v == 0)
            {
                // this is a null dihedral, e.g. for perturbation. Make sure
                // that the periodicity is 1, else otherwise openmm will complain
                dih_params.append(boost::make_tuple(atom0, atom1,
                                                    atom2, atom3,
                                                    1, phase, v));
                is_improper.append(false);
            }
            else
            {
                qWarning() << "IGNORING DIHEDRAL WITH WEIRD PERIODICITY" << dihparam.toString();
            }
        }
    }

    // now the impropers
    for (auto it = params.impropers().constBegin();
         it != params.impropers().constEnd();
         ++it)
    {
        const auto impid = it.key().map(molinfo);
        const auto &impparam = it.value().first;

        const int atom0 = impid.get<0>().value();
        const int atom1 = impid.get<1>().value();
        const int atom2 = impid.get<2>().value();
        const int atom3 = impid.get<3>().value();

        for (const auto &term : impparam.terms())
        {
            const double v = term.k() * dihedral_k_to_openmm;
            const double phase = term.phase();                      // already in radians
            const int periodicity = std::round(term.periodicity()); // this is just an integer

            if (periodicity > 0)
            {
                dih_params.append(boost::make_tuple(atom0, atom1,
                                                    atom2, atom3,
                                                    periodicity, phase, v));
                is_improper.append(true);
            }
            else if (periodicity == 0 and v == 0)
            {
                // this is a null dihedral, e.g. for perturbation. Make sure
                // that the periodicity is 1, else otherwise openmm will complain
                dih_params.append(boost::make_tuple(atom0, atom1,
                                                    atom2, atom3,
                                                    1, phase, v));
                is_improper.append(true);
            }
            else
            {
                qWarning() << "IGNORING IMPROPER WITH WEIRD PERIODICITY" << impparam.toString();
            }
        }
    }

    // now the CMAP terms
    cmap_params.clear();

    const auto cmap_funcs = params.cmapFunctions();

    if (not cmap_funcs.isEmpty())
    {
        for (const auto &func : cmap_funcs.parameters())
        {
            const int atom0 = molinfo.atomIdx(func.atom0()).value();
            const int atom1 = molinfo.atomIdx(func.atom1()).value();
            const int atom2 = molinfo.atomIdx(func.atom2()).value();
            const int atom3 = molinfo.atomIdx(func.atom3()).value();
            const int atom4 = molinfo.atomIdx(func.atom4()).value();

            cmap_params.append(boost::make_tuple(atom0, atom1, atom2, atom3, atom4,
                                                 func.parameter()));
        }
    }

    if (is_perturbable)
    {
        // Add any CMAP terms that exist only in the other state,
        // using the same atoms but a zero grid for this (missing) state.
        const auto cmap_funcs1 = params1.cmapFunctions();

        for (const auto &func1 : cmap_funcs1.parameters())
        {
            const int atom0 = molinfo.atomIdx(func1.atom0()).value();
            const int atom1 = molinfo.atomIdx(func1.atom1()).value();
            const int atom2 = molinfo.atomIdx(func1.atom2()).value();
            const int atom3 = molinfo.atomIdx(func1.atom3()).value();
            const int atom4 = molinfo.atomIdx(func1.atom4()).value();

            bool found = false;

            for (const auto &existing : cmap_params)
            {
                if (boost::get<0>(existing) == atom0 and
                    boost::get<1>(existing) == atom1 and
                    boost::get<2>(existing) == atom2 and
                    boost::get<3>(existing) == atom3 and
                    boost::get<4>(existing) == atom4)
                {
                    found = true;
                    break;
                }
            }

            if (not found)
            {
                const int N = func1.parameter().nRows();
                const SireBase::Array2D<double> null_grid(N, N, 0.0);
                cmap_params.append(boost::make_tuple(atom0, atom1, atom2, atom3, atom4,
                                                     SireMM::CMAPParameter(null_grid)));
            }
        }
    }

    // Build virtual site definitions for any extra-point atoms detected above.
    // Weights are derived from the actual atomic coordinates so that any 4- or
    // 5-point water model (OPC, TIP4P, TIP5P, …) is handled automatically.
    virtual_sites.clear();

    if (not vsite_idxs.isEmpty())
    {
        // Map atom name → molecule-local index (first match wins).
        QHash<QString, int> name_to_idx;

        for (int i = 0; i < nats; ++i)
        {
            const QString name = mol.atom(SireMol::AtomIdx(i)).name().value();

            if (not name_to_idx.contains(name))
                name_to_idx.insert(name, i);
        }

        auto find_idx = [&](std::initializer_list<const char *> candidates) -> int
        {
            for (const char *n : candidates)
            {
                auto it = name_to_idx.find(QString(n));

                if (it != name_to_idx.end())
                    return it.value();
            }

            return -1;
        };

        const int o_idx = find_idx({"O", "OW"});
        const int h1_idx = find_idx({"H1", "HW1"});
        const int h2_idx = find_idx({"H2", "HW2"});

        if (o_idx < 0 or h1_idx < 0 or h2_idx < 0)
        {
            throw SireError::incompatible_error(
                QObject::tr("Molecule %1 contains virtual site atoms (%2) but the expected "
                            "parent atoms (O/OW, H1/HW1, H2/HW2) could not be found. "
                            "Cannot register virtual sites for this molecule.")
                    .arg(number.toString())
                    .arg(vsite_idxs.count()),
                CODELOC);
        }
        else
        {
            const auto &O = coords[o_idx];
            const auto &H1 = coords[h1_idx];
            const auto &H2 = coords[h2_idx];

            // Bisector vector in the molecular plane: (H1-O) + (H2-O)
            const double bx = (H1[0] - O[0]) + (H2[0] - O[0]);
            const double by = (H1[1] - O[1]) + (H2[1] - O[1]);
            const double bz = (H1[2] - O[2]) + (H2[2] - O[2]);
            const double bisect_sq = bx * bx + by * by + bz * bz;

            // Cross product (H1-O) x (H2-O) — needed for out-of-plane sites (TIP5P)
            const double d1x = H1[0] - O[0], d1y = H1[1] - O[1], d1z = H1[2] - O[2];
            const double d2x = H2[0] - O[0], d2y = H2[1] - O[1], d2z = H2[2] - O[2];
            const double cx = d1y * d2z - d1z * d2y;
            const double cy = d1z * d2x - d1x * d2z;
            const double cz = d1x * d2y - d1y * d2x;
            const double cross_sq = cx * cx + cy * cy + cz * cz;

            // ── 4-point water (OPC, TIP4P): single EP on the bisector ──────
            const int ep_idx = find_idx({"EPW", "MW"});

            if (ep_idx >= 0 and vsite_idxs.contains(ep_idx) and bisect_sq > 1e-20)
            {
                const auto &EP = coords[ep_idx];
                const double ex = EP[0] - O[0];
                const double ey = EP[1] - O[1];
                const double ez = EP[2] - O[2];
                const double a = (ex * bx + ey * by + ez * bz) / bisect_sq;

                VirtualSiteInfo vs;
                vs.type = VirtualSiteInfo::ThreeParticleAverage;
                vs.vsite_idx = ep_idx;
                vs.p1_idx = o_idx;
                vs.p2_idx = h1_idx;
                vs.p3_idx = h2_idx;
                vs.w1 = 1.0 - 2.0 * a;
                vs.w2 = a;
                vs.w3 = a;
                vs.w12 = vs.w13 = vs.wCross = 0.0;
                virtual_sites.append(vs);
            }

            // ── 5-point water (TIP5P): two out-of-plane EPs ─────────────────
            const int ep1_idx = find_idx({"EP1", "LP1"});
            const int ep2_idx = find_idx({"EP2", "LP2"});

            if (ep1_idx >= 0 and ep2_idx >= 0 and
                vsite_idxs.contains(ep1_idx) and vsite_idxs.contains(ep2_idx) and
                bisect_sq > 1e-20 and cross_sq > 1e-20)
            {
                const auto &EP1 = coords[ep1_idx];
                const auto &EP2 = coords[ep2_idx];

                // a = dot((EP1+EP2)/2 - O, bisect) / bisect_sq
                const double mx = 0.5 * (EP1[0] + EP2[0]) - O[0];
                const double my = 0.5 * (EP1[1] + EP2[1]) - O[1];
                const double mz = 0.5 * (EP1[2] + EP2[2]) - O[2];
                const double a = (mx * bx + my * by + mz * bz) / bisect_sq;

                // b = dot(EP1-EP2, cross) / (2 * cross_sq)
                const double dx = EP1[0] - EP2[0];
                const double dy = EP1[1] - EP2[1];
                const double dz = EP1[2] - EP2[2];
                const double b = (dx * cx + dy * cy + dz * cz) / (2.0 * cross_sq);

                // EP1: wCross = +b
                {
                    VirtualSiteInfo vs;
                    vs.type = VirtualSiteInfo::OutOfPlane;
                    vs.vsite_idx = ep1_idx;
                    vs.p1_idx = o_idx;
                    vs.p2_idx = h1_idx;
                    vs.p3_idx = h2_idx;
                    vs.w1 = vs.w2 = vs.w3 = 0.0;
                    vs.w12 = a;
                    vs.w13 = a;
                    vs.wCross = b;
                    virtual_sites.append(vs);
                }

                // EP2: wCross = -b
                {
                    VirtualSiteInfo vs;
                    vs.type = VirtualSiteInfo::OutOfPlane;
                    vs.vsite_idx = ep2_idx;
                    vs.p1_idx = o_idx;
                    vs.p2_idx = h1_idx;
                    vs.p3_idx = h2_idx;
                    vs.w1 = vs.w2 = vs.w3 = 0.0;
                    vs.w12 = a;
                    vs.w13 = a;
                    vs.wCross = -b;
                    virtual_sites.append(vs);
                }
            }
        }

        if (virtual_sites.size() != vsite_idxs.count())
        {
            throw SireError::incompatible_error(
                QObject::tr("Molecule %1: detected %2 virtual site atom(s) but only "
                            "registered %3. Check atom geometry (degenerate coordinates?) "
                            "or atom naming conventions.")
                    .arg(number.toString())
                    .arg(vsite_idxs.count())
                    .arg(virtual_sites.size()),
                CODELOC);
        }
    }

    this->buildExceptions(mol, constrained_pairs, map);
}

bool is_ghost(const boost::tuple<double, double, double> &clj)
{
    return boost::get<0>(clj) == 0 and (boost::get<1>(clj) == 0 or boost::get<2>(clj) == 0);
}

bool is_ghost_charge(const boost::tuple<double, double, double> &clj)
{
    return boost::get<0>(clj) == 0;
}

bool is_ghost_lj(const boost::tuple<double, double, double> &clj)
{
    return boost::get<1>(clj) == 0 or boost::get<2>(clj) == 0;
}

/** Go through all of the internals and compare them to the perturbed
 *  state. Ensure that there is a one-to-one mapping, with them all
 *  in the same order. Any that are missing are added as nulls in
 *  the correct end state.
 */
void OpenMMMolecule::alignInternals(const PropertyMap &map)
{
    // first go through an see which atoms are ghosts
    // While we do this, set the alpha values for the
    // reference and perturbed molecules
    if (cljs.count() != perturbed->cljs.count())
        throw SireError::incompatible_error(QObject::tr(
                                                "Different number of CLJ parameters between the reference "
                                                "(%1) and perturbed (%2) states.")
                                                .arg(cljs.count())
                                                .arg(perturbed->cljs.count()),
                                            CODELOC);

    this->alphas = QVector<double>(cljs.count(), 0.0);
    this->kappas = QVector<double>(cljs.count(), 0.0);
    this->perturbed->alphas = this->alphas;
    this->perturbed->kappas = this->kappas;

    for (int i = 0; i < this->nAtoms(); ++i)
    {
        const auto &clj0 = cljs.at(i);
        const auto &clj1 = perturbed->cljs.at(i);

        if (clj0 != clj1)
        {
            if (is_ghost(clj0))
            {
                // ghost atoms are only ghosts is they are real in at
                // least one end state (cannot be both a to_ghost and
                // a from_ghost atom - this is also implicitly tested
                // for above in the clj0 != clj1)
                if (not is_ghost(clj1))
                {
                    from_ghost_idxs.insert(i);

                    // alpha is 1 for the reference state for ghost atoms
                    // (and will be 0 for the perturbed state)
                    this->alphas[i] = 1.0;

                    // kappa is 1 for both end states for ghost atoms
                    this->kappas[i] = 1.0;
                    this->perturbed->kappas[i] = 1.0;

                    if (this->has_vs)
                    {
                        auto atom_vs = this->vs_parents.property(std::to_string(i).c_str()).asAnArray();
                        for (int vs = 0; vs < atom_vs.size(); ++vs)
                        {
                            int vs_index = this->nAtoms() + atom_vs.at(vs).asAnInteger();
                            from_ghost_idxs.insert(vs_index);
                            this->alphas[vs_index] = 1.0;
                            this->kappas[vs_index] = 1.0;
                            this->perturbed->kappas[vs_index] = 1.0;
                        }
                    }
                }
            }
            else if (is_ghost(clj1))
            {
                to_ghost_idxs.insert(i);

                // alpha is 1 for the perturbed state for ghost atoms
                // (and will be 0 for the reference state)
                this->perturbed->alphas[i] = 1.0;

                // kappa is 1 for both end states for ghost atoms
                this->kappas[i] = 1.0;
                this->perturbed->kappas[i] = 1.0;

                if (this->has_vs)
                {
                    auto atom_vs = this->vs_parents.property(std::to_string(i).c_str()).asAnArray();
                    for (int vs = 0; vs < atom_vs.size(); ++vs)
                    {
                        int vs_index = this->nAtoms() + atom_vs.at(vs).asAnInteger();
                        to_ghost_idxs.insert(vs_index);
                        this->perturbed->alphas[vs_index] = 1.0;
                        this->kappas[vs_index] = 1.0;
                        this->perturbed->kappas[vs_index] = 1.0;
                    }
                }
            }
        }
    }

    QVector<boost::tuple<int, int, double, double>> bond_params_1;
    bond_params_1.reserve(bond_params.count());

    QVector<bool> found_index_0(bond_params.count(), false);
    QVector<bool> found_index_1(perturbed->bond_params.count(), false);

    for (int i = 0; i < bond_params.count(); ++i)
    {
        const auto &bond0 = bond_params.at(i);

        int atom0 = boost::get<0>(bond0);
        int atom1 = boost::get<1>(bond0);

        bool found = false;

        for (int j = 0; j < perturbed->bond_params.count(); ++j)
        {
            if (not found_index_1[j])
            {
                const auto &bond1 = perturbed->bond_params.at(j);

                if (boost::get<0>(bond1) == atom0 and boost::get<1>(bond1) == atom1)
                {
                    // we have found the matching bond!
                    bond_params_1.append(bond1);
                    found_index_0[i] = true;
                    found_index_1[j] = true;
                    found = true;
                    break;
                }
            }
        }

        if (not found)
        {
            // add a null bond with the same r0, but null k
            found_index_0[i] = true;
            bond_params_1.append(boost::tuple<int, int, double, double>(atom0, atom1, boost::get<2>(bond0), 0.0));
        }
    }

    for (int j = 0; j < perturbed->bond_params.count(); ++j)
    {
        if (not found_index_1[j])
        {
            // need to add a bond missing in the reference state
            const auto &bond1 = perturbed->bond_params.at(j);

            int atom0 = boost::get<0>(bond1);
            int atom1 = boost::get<1>(bond1);

            // add a null bond with the same r0, but null k
            bond_params.append(boost::tuple<int, int, double, double>(atom0, atom1, boost::get<2>(bond1), 0.0));
            bond_params_1.append(bond1);

            found_index_1[j] = true;

            unbonded_atoms.remove(atom0);
            unbonded_atoms.remove(atom1);
        }
    }

    // all of found_index_0 and found_index_1 should be true...
    if (found_index_0.indexOf(false) != -1 or found_index_1.indexOf(false) != -1)
    {
        throw SireError::program_bug(QObject::tr(
                                         "Failed to align the bonds!"),
                                     CODELOC);
    }

    perturbed->bond_params = bond_params_1;

    QVector<boost::tuple<int, int, int, double, double>> ang_params_1;
    ang_params_1.reserve(ang_params.count());

    found_index_0 = QVector<bool>(ang_params.count(), false);
    found_index_1 = QVector<bool>(perturbed->ang_params.count(), false);

    for (int i = 0; i < ang_params.count(); ++i)
    {
        const auto &ang0 = ang_params.at(i);

        int atom0 = boost::get<0>(ang0);
        int atom1 = boost::get<1>(ang0);
        int atom2 = boost::get<2>(ang0);

        bool found = false;

        for (int j = 0; j < perturbed->ang_params.count(); ++j)
        {
            if (not found_index_1[j])
            {
                const auto &ang1 = perturbed->ang_params.at(j);

                if (boost::get<0>(ang1) == atom0 and boost::get<1>(ang1) == atom1 and boost::get<2>(ang1) == atom2)
                {
                    // we have found the matching angle!
                    ang_params_1.append(ang1);
                    found_index_0[i] = true;
                    found_index_1[j] = true;
                    found = true;
                    break;
                }
            }
        }

        if (not found)
        {
            // add a null angle with the same theta0, but null k
            found_index_0[i] = true;
            ang_params_1.append(boost::tuple<int, int, int, double, double>(atom0, atom1, atom2, boost::get<3>(ang0), 0.0));
        }
    }

    for (int j = 0; j < perturbed->ang_params.count(); ++j)
    {
        if (not found_index_1[j])
        {
            // need to add a bond missing in the reference state
            const auto &ang1 = perturbed->ang_params.at(j);

            int atom0 = boost::get<0>(ang1);
            int atom1 = boost::get<1>(ang1);
            int atom2 = boost::get<2>(ang1);

            // add a null angle with the same theta0, but null k
            ang_params.append(boost::tuple<int, int, int, double, double>(atom0, atom1, atom2, boost::get<3>(ang1), 0.0));
            ang_params_1.append(ang1);

            found_index_1[j] = true;
        }
    }

    // all of found_index_0 and found_index_1 should be true...
    if (found_index_0.indexOf(false) != -1 or found_index_1.indexOf(false) != -1)
    {
        throw SireError::program_bug(QObject::tr(
                                         "Failed to align the angles!"),
                                     CODELOC);
    }

    perturbed->ang_params = ang_params_1;

    QVector<boost::tuple<int, int, int, int, int, double, double>> dih_params_1;
    QVector<bool> is_improper_1;
    dih_params_1.reserve(dih_params.count());
    is_improper_1.reserve(dih_params.count());

    found_index_0 = QVector<bool>(dih_params.count(), false);
    found_index_1 = QVector<bool>(perturbed->dih_params.count(), false);

    for (int i = 0; i < dih_params.count(); ++i)
    {
        const auto &dih0 = dih_params.at(i);
        const bool is_improper0 = is_improper.at(i);

        int atom0 = boost::get<0>(dih0);
        int atom1 = boost::get<1>(dih0);
        int atom2 = boost::get<2>(dih0);
        int atom3 = boost::get<3>(dih0);

        bool found = false;

        for (int j = 0; j < perturbed->dih_params.count(); ++j)
        {
            if (not found_index_1[j])
            {
                const auto &dih1 = perturbed->dih_params.at(j);
                const bool is_improper1 = perturbed->is_improper.at(j);

                // we need to match all of the atoms AND the periodicity
                if (boost::get<0>(dih1) == atom0 and boost::get<1>(dih1) == atom1 and
                    boost::get<2>(dih1) == atom2 and boost::get<3>(dih1) == atom3 and
                    boost::get<4>(dih0) == boost::get<4>(dih1))
                {
                    // we have found the matching torsion!
                    dih_params_1.append(dih1);
                    is_improper_1.append(is_improper1);
                    found_index_0[i] = true;
                    found_index_1[j] = true;
                    found = true;
                    break;
                }
            }
        }

        if (not found)
        {
            // add a null dihedral with the same periodicity and phase, but null k
            dih_params_1.append(boost::tuple<int, int, int, int, int, double, double>(atom0, atom1, atom2, atom3, boost::get<4>(dih0), boost::get<5>(dih0), 0.0));
            is_improper_1.append(is_improper0);
            found_index_0[i] = true;
        }
    }

    for (int j = 0; j < perturbed->dih_params.count(); ++j)
    {
        if (not found_index_1[j])
        {
            // need to add a dihedral missing in the reference state
            const auto &dih1 = perturbed->dih_params.at(j);
            const auto is_improper1 = perturbed->is_improper.at(j);

            int atom0 = boost::get<0>(dih1);
            int atom1 = boost::get<1>(dih1);
            int atom2 = boost::get<2>(dih1);
            int atom3 = boost::get<3>(dih1);

            // add a null dihedral with the same periodicity and phase, but null k
            dih_params.append(boost::tuple<int, int, int, int, int, double, double>(atom0, atom1, atom2, atom3, boost::get<4>(dih1), boost::get<5>(dih1), 0.0));
            is_improper.append(is_improper1);
            dih_params_1.append(dih1);
            is_improper_1.append(is_improper1);
            found_index_1[j] = true;
        }
    }

    // all of found_index_0 and found_index_1 should be true...
    if (found_index_0.indexOf(false) != -1 or found_index_1.indexOf(false) != -1)
    {
        throw SireError::program_bug(QObject::tr(
                                         "Failed to align the dihedrals!"),
                                     CODELOC);
    }

    perturbed->dih_params = dih_params_1;
    perturbed->is_improper = is_improper_1;
    is_improper = is_improper_1;

    // now align all of the exceptions - this should allow the bonding
    // to change during the perturbation
    QVector<boost::tuple<int, int, double, double>> exception_params_1;
    exception_params_1.reserve(exception_params.count());

    found_index_0 = QVector<bool>(exception_params.count(), false);
    found_index_1 = QVector<bool>(perturbed->exception_params.count(), false);

    for (int i = 0; i < exception_params.count(); ++i)
    {
        const auto &ex0 = exception_params.at(i);

        int atom0 = boost::get<0>(ex0);
        int atom1 = boost::get<1>(ex0);

        bool found = false;

        for (int j = 0; j < perturbed->exception_params.count(); ++j)
        {
            const auto &ex1 = perturbed->exception_params.at(j);

            if (boost::get<0>(ex1) == atom0 and boost::get<1>(ex1) == atom1)
            {
                // we have found the matching exception!
                exception_params_1.append(ex1);
                found_index_0[i] = true;
                found_index_1[j] = true;
                found = true;
                break;
            }
        }

        if (not found)
        {
            // add a null exception with the same scale factors
            exception_params_1.append(boost::tuple<int, int, double, double>(atom0, atom1, 1.0, 1.0));
            found_index_0[i] = true;
        }
    }

    for (int j = 0; j < perturbed->exception_params.count(); ++j)
    {
        if (not found_index_1[j])
        {
            // need to add an exception missing in the reference state
            const auto &ex1 = perturbed->exception_params.at(j);

            int atom0 = boost::get<0>(ex1);
            int atom1 = boost::get<1>(ex1);

            // add a null exception
            exception_params.append(boost::tuple<int, int, double, double>(atom0, atom1, 1.0, 1.0));
            exception_params_1.append(ex1);
            found_index_1[j] = true;
        }
    }

    // all of found_index_0 and found_index_1 should be true...
    if (found_index_0.indexOf(false) != -1 or found_index_1.indexOf(false) != -1)
    {
        throw SireError::program_bug(QObject::tr(
                                         "Failed to align the exceptions!"),
                                     CODELOC);
    }

    perturbed->exception_params = exception_params_1;

    if (exception_params.count() != perturbed->exception_params.count())
    {
        throw SireError::program_bug(QObject::tr(
                                         "Different number of exceptions between the reference "
                                         "(%1) and perturbed (%2) states.")
                                         .arg(exception_params.count())
                                         .arg(perturbed->exception_params.count()),
                                     CODELOC);
    }

    // align the CMAP parameters between the two end states
    QVector<boost::tuple<int, int, int, int, int, SireMM::CMAPParameter>> cmap_params_1;
    cmap_params_1.reserve(cmap_params.count());

    found_index_0 = QVector<bool>(cmap_params.count(), false);
    found_index_1 = QVector<bool>(perturbed->cmap_params.count(), false);

    for (int i = 0; i < cmap_params.count(); ++i)
    {
        const auto &cmap0 = cmap_params.at(i);

        const int atom0 = boost::get<0>(cmap0);
        const int atom1 = boost::get<1>(cmap0);
        const int atom2 = boost::get<2>(cmap0);
        const int atom3 = boost::get<3>(cmap0);
        const int atom4 = boost::get<4>(cmap0);

        bool found = false;

        for (int j = 0; j < perturbed->cmap_params.count(); ++j)
        {
            if (not found_index_1[j])
            {
                const auto &cmap1 = perturbed->cmap_params.at(j);

                if (boost::get<0>(cmap1) == atom0 and
                    boost::get<1>(cmap1) == atom1 and
                    boost::get<2>(cmap1) == atom2 and
                    boost::get<3>(cmap1) == atom3 and
                    boost::get<4>(cmap1) == atom4)
                {
                    cmap_params_1.append(cmap1);
                    found_index_0[i] = true;
                    found_index_1[j] = true;
                    found = true;
                    break;
                }
            }
        }

        if (not found)
        {
            // add a null CMAP (zero grid) for the missing perturbed state
            found_index_0[i] = true;
            const int N = boost::get<5>(cmap0).nRows();
            const SireBase::Array2D<double> null_grid(N, N, 0.0);
            cmap_params_1.append(boost::make_tuple(atom0, atom1, atom2, atom3, atom4,
                                                   SireMM::CMAPParameter(null_grid)));
        }
    }

    for (int j = 0; j < perturbed->cmap_params.count(); ++j)
    {
        if (not found_index_1[j])
        {
            // add a CMAP term missing in the reference state
            const auto &cmap1 = perturbed->cmap_params.at(j);

            const int atom0 = boost::get<0>(cmap1);
            const int atom1 = boost::get<1>(cmap1);
            const int atom2 = boost::get<2>(cmap1);
            const int atom3 = boost::get<3>(cmap1);
            const int atom4 = boost::get<4>(cmap1);

            // add a null CMAP to the reference state
            const int N = boost::get<5>(cmap1).nRows();
            const SireBase::Array2D<double> null_grid(N, N, 0.0);
            cmap_params.append(boost::make_tuple(atom0, atom1, atom2, atom3, atom4,
                                                 SireMM::CMAPParameter(null_grid)));
            cmap_params_1.append(cmap1);
            found_index_1[j] = true;
        }
    }

    if (found_index_0.indexOf(false) != -1 or found_index_1.indexOf(false) != -1)
    {
        throw SireError::program_bug(QObject::tr(
                                         "Failed to align the CMAP parameters!"),
                                     CODELOC);
    }

    perturbed->cmap_params = cmap_params_1;
}

/** Internal function that builds all of the exceptions for all of the
    atoms in the molecule
*/
void OpenMMMolecule::buildExceptions(const Molecule &mol,
                                     QSet<qint64> &constrained_pairs,
                                     const PropertyMap &map)
{
    // we will build the complete exception list, and will not rely
    // on this list being built by an OpenMM forcefield. This is because
    // we need to allow this set to morph
    exception_params.clear();

    // save memory
    if (unbonded_atoms.isEmpty())
        unbonded_atoms = QSet<qint32>();

    const int nats = this->atoms.count();

    const auto &nbpairs = mol.property(map["intrascale"]).asA<CLJNBPairs>();

    const int ncgs = mol.nCutGroups();

    auto add_exception = [&](const AtomIdx &atom0, const AtomIdx &atom1,
                             double cscl, double ljscl)
    {
        if (cscl != 1 or ljscl != 1)
        {
            const int i = atom0.value();
            const int j = atom1.value();

            exception_params.append(boost::make_tuple(i, j, cscl, ljscl));

            if (cscl == 0 and ljscl == 0)
            {
                // are any of these atoms unbonded? If so, then
                // we will need to add a constraint to hold them
                // in place
                if (unbonded_atoms.contains(i) or unbonded_atoms.contains(j))
                {
                    if (not constrained_pairs.contains(to_pair(i, j)))
                    {
                        const auto delta = coords[j] - coords[i];
                        const auto length = std::sqrt((delta[0] * delta[0]) +
                                                      (delta[1] * delta[1]) +
                                                      (delta[2] * delta[2]));
                        constraints.append(boost::make_tuple(i, j, getSharedConstraintLength(length)));
                        constrained_pairs.insert(to_pair(i, j));
                    }
                }
            }
        }
    };

    // loop over all pairs of CutGroups and get the NB scale factors
    if (ncgs == 1)
    {
        if (nats == 1)
        {
            // nothing to do :-)
        }
        else if (nats == 2)
        {
            // two atoms must be excluded
            exception_params.append(boost::make_tuple(0, 1, 0.0, 0.0));

            if (unbonded_atoms.contains(0) or unbonded_atoms.contains(1))
            {
                // these atoms are not bonded - we need to add a constraint
                // to keep them in place
                const auto delta = coords[1] - coords[0];
                const auto length = std::sqrt((delta[0] * delta[0]) +
                                              (delta[1] * delta[1]) +
                                              (delta[2] * delta[2]));
                constraints.append(boost::make_tuple(0, 1, getSharedConstraintLength(length)));
                constrained_pairs.insert(to_pair(0, 1));
            }
        }
        else if (nats == 3)
        {
            // three atoms must be excluded
            exception_params.append(boost::make_tuple(0, 1, 0.0, 0.0));
            exception_params.append(boost::make_tuple(1, 2, 0.0, 0.0));
            exception_params.append(boost::make_tuple(0, 2, 0.0, 0.0));

            if (unbonded_atoms.contains(0) or unbonded_atoms.contains(1) or unbonded_atoms.contains(2))
            {
                // these atoms are not bonded - we need to add a constraint
                // to keep them in place
                auto delta = coords[1] - coords[0];
                auto length = std::sqrt((delta[0] * delta[0]) +
                                        (delta[1] * delta[1]) +
                                        (delta[2] * delta[2]));
                constraints.append(boost::make_tuple(0, 1, getSharedConstraintLength(length)));
                constrained_pairs.insert(to_pair(0, 1));

                delta = coords[2] - coords[0];
                length = std::sqrt((delta[0] * delta[0]) +
                                   (delta[1] * delta[1]) +
                                   (delta[2] * delta[2]));
                constraints.append(boost::make_tuple(0, 2, getSharedConstraintLength(length)));
                constrained_pairs.insert(to_pair(0, 2));

                delta = coords[2] - coords[1];
                length = std::sqrt((delta[0] * delta[0]) +
                                   (delta[1] * delta[1]) +
                                   (delta[2] * delta[2]));
                constraints.append(boost::make_tuple(1, 2, getSharedConstraintLength(length)));
                constrained_pairs.insert(to_pair(1, 2));
            }
        }
        else
        {
            // we only need to worry about ourselves
            const auto &cgpairs = nbpairs.get(CGIdx(0), CGIdx(0));

            if (cgpairs.isEmpty())
            {
                // all of the pairs have the same value (surprising!)
                const auto &cljscl = cgpairs.defaultValue();

                if (cljscl.coulomb() != 1 or cljscl.lj() != 1)
                {
                    for (int i = 0; i < nats - 1; ++i)
                    {
                        for (int j = i + 1; j < nats; ++j)
                        {
                            add_exception(AtomIdx(i), AtomIdx(j),
                                          cljscl.coulomb(), cljscl.lj());
                        }
                    }
                }
            }
            else
            {
                // the pairs have different values, so add these in
                for (int i = 0; i < nats - 1; ++i)
                {
                    for (int j = i + 1; j < nats; ++j)
                    {
                        const auto &scl = cgpairs.get(i, j);

                        if (scl.coulomb() != 1 or scl.lj() != 1)
                        {
                            add_exception(AtomIdx(i), AtomIdx(j),
                                          scl.coulomb(), scl.lj());
                        }
                    }
                }
            }
        }
    }
    else
    {
        const auto &molinfo = mol.data().info();

        // do all individual cutgroups
        for (int icg = 0; icg < ncgs; ++icg)
        {
            const int i_nats = molinfo.nAtoms(CGIdx(icg));

            const auto &cgpairs = nbpairs.get(CGIdx(icg), CGIdx(icg));

            if (cgpairs.isEmpty())
            {
                const auto &scl = cgpairs.defaultValue();

                if (scl.coulomb() != 1 or scl.lj() != 1)
                {
                    // all of the pairs are excluded for all atoms
                    for (int i = 0; i < i_nats - 1; ++i)
                    {
                        for (int j = i + 1; j < i_nats; ++j)
                        {
                            add_exception(molinfo.atomIdx(CGAtomIdx(CGIdx(icg), Index(i))),
                                          molinfo.atomIdx(CGAtomIdx(CGIdx(icg), Index(j))),
                                          scl.coulomb(), scl.lj());
                        }
                    }
                }
            }
            else
            {
                // all of the pairs are excluded for all atoms
                for (int i = 0; i < i_nats - 1; ++i)
                {
                    for (int j = i + 1; j < i_nats; ++j)
                    {
                        const auto &scl = cgpairs.get(i, j);

                        if (scl.coulomb() != 1 or scl.lj() != 1)
                        {
                            add_exception(molinfo.atomIdx(CGAtomIdx(CGIdx(icg), Index(i))),
                                          molinfo.atomIdx(CGAtomIdx(CGIdx(icg), Index(j))),
                                          scl.coulomb(), scl.lj());
                        }
                    }
                }
            }
        }

        // do all cutgroup pairs
        for (int icg = 0; icg < ncgs - 1; ++icg)
        {
            const int i_nats = molinfo.nAtoms(CGIdx(icg));

            for (int jcg = icg + 1; jcg < ncgs; ++jcg)
            {
                const int j_nats = molinfo.nAtoms(CGIdx(jcg));

                const auto &cgpairs = nbpairs.get(CGIdx(icg), CGIdx(jcg));

                if (cgpairs.isEmpty())
                {
                    const auto &scl = cgpairs.defaultValue();

                    if (scl.coulomb() != 1 or scl.lj() != 1)
                    {
                        // all of the pairs are excluded for all atoms
                        for (int i = 0; i < i_nats; ++i)
                        {
                            for (int j = 0; j < j_nats; ++j)
                            {
                                add_exception(molinfo.atomIdx(CGAtomIdx(CGIdx(icg), Index(i))),
                                              molinfo.atomIdx(CGAtomIdx(CGIdx(jcg), Index(j))),
                                              scl.coulomb(), scl.lj());
                            }
                        }
                    }
                }
                else
                {
                    // all of the pairs are excluded for all atoms
                    for (int i = 0; i < i_nats; ++i)
                    {
                        for (int j = 0; j < j_nats; ++j)
                        {
                            const auto &scl = cgpairs.get(i, j);

                            if (scl.coulomb() != 1 or scl.lj() != 1)
                            {
                                add_exception(molinfo.atomIdx(CGAtomIdx(CGIdx(icg), Index(i))),
                                              molinfo.atomIdx(CGAtomIdx(CGIdx(jcg), Index(j))),
                                              scl.coulomb(), scl.lj());
                            }
                        }
                    }
                }
            }
        }
    }

    // Add virtual site exceptions
    if (this->has_vs)
    {
        int n_exceptions = exception_params.count();
        for (int exc = 0; exc < n_exceptions; ++exc)
        {
            const auto &param = exception_params[exc];
            const auto atom0 = boost::get<0>(param);
            const auto atom1 = boost::get<1>(param);
            const auto coul_14_scale = boost::get<2>(param);
            const auto lj_14_scale = boost::get<3>(param);

            int n_atoms = this->coords.count();

            auto vs_on_0 = vs_parents.property(std::to_string(atom0).c_str()).asAnArray();
            auto vs_on_1 = vs_parents.property(std::to_string(atom1).c_str()).asAnArray();

            // Not add_exception because we don't want to add constraints between virtual sites
            // Scaling factors are inherited from the parent atom exception
            for (int vs0 = 0; vs0 < vs_on_0.size(); ++vs0)
            {
                int vs0_index = vs_on_0.at(vs0).asAnInteger() + n_atoms;
                exception_params.append(boost::make_tuple(vs0_index, atom1, coul_14_scale, lj_14_scale));
                for (int vs1 = 0; vs1 < vs_on_1.size(); ++vs1)
                {
                    int vs1_index = vs_on_1.at(vs1).asAnInteger() + n_atoms;
                    exception_params.append(boost::make_tuple(vs0_index, vs1_index, coul_14_scale, lj_14_scale));
                }
            }

            // We need an additional loop for the case where atom 0 has no virtual sites
            for (int vs1 = 0; vs1 < vs_on_1.size(); ++vs1)
            {
                int vs1_index = vs_on_1.at(vs1).asAnInteger() + n_atoms;
                exception_params.append(boost::make_tuple(atom0, vs1_index, coul_14_scale, lj_14_scale));
            }
        }
    }
}

void OpenMMMolecule::copyInCoordsAndVelocities(OpenMM::Vec3 *c, OpenMM::Vec3 *v) const
{
    const auto *coords_data = coords.constData();

    if (c != 0 and coords_data != 0)
    {
        const int nats = coords.count();

        for (int i = 0; i < nats; ++i)
        {
            *c = coords_data[i];
            c += 1;
        }
    }

    const auto *vels_data = vels.constData();

    if (v != 0 and vels_data != 0)
    {
        const int nats = vels.count();

        for (int i = 0; i < nats; ++i)
        {
            *v = vels_data[i];
            v += 1;
        }
    }
}

/** Return the number of atoms in this molecule */
int OpenMMMolecule::nAtoms() const
{
    return this->coords.count();
}

/** Return the number of ghost atoms (sum of to_ghosts and from_ghosts) */
int OpenMMMolecule::nGhostAtoms() const
{
    return from_ghost_idxs.count() + to_ghost_idxs.count();
}

/** Return the alpha parameters of all atoms in atom order for
 *  this molecule
 */
QVector<double> OpenMMMolecule::getAlphas() const
{
    return this->alphas;
}

/** Return the kappa parameters for all atoms in atom order for
 *  this molecule
 */
QVector<double> OpenMMMolecule::getKappas() const
{
    return this->kappas;
}

/** Return all of the atom charges in atom order for this molecule */
QVector<double> OpenMMMolecule::getCharges() const
{
    const int natoms = this->cljs.count();

    QVector<double> charges(natoms);

    auto charges_data = charges.data();
    const auto cljs_data = this->cljs.constData();

    for (int i = 0; i < natoms; ++i)
    {
        charges_data[i] = boost::get<0>(cljs_data[i]);
    }

    return charges;
}

/** Return all of the LJ sigma parameters in atom order for this molecule */
QVector<double> OpenMMMolecule::getSigmas() const
{
    const int natoms = this->cljs.count();

    QVector<double> sigmas(natoms);

    auto sigmas_data = sigmas.data();
    const auto cljs_data = this->cljs.constData();

    for (int i = 0; i < natoms; ++i)
    {
        sigmas_data[i] = boost::get<1>(cljs_data[i]);
    }

    return sigmas;
}

/** Return all of the LJ epsilon parameters in atom order for this molecule */
QVector<double> OpenMMMolecule::getEpsilons() const
{
    const int natoms = this->cljs.count();

    QVector<double> epsilons(natoms);

    auto epsilons_data = epsilons.data();
    const auto cljs_data = this->cljs.constData();

    for (int i = 0; i < natoms; ++i)
    {
        epsilons_data[i] = boost::get<2>(cljs_data[i]);
    }

    return epsilons;
}

/** Return all of the bond k parameters in bond order for this molecule */
QVector<double> OpenMMMolecule::getBondKs() const
{
    const int nbonds = this->bond_params.count();

    QVector<double> bond_ks(nbonds);

    auto bond_ks_data = bond_ks.data();
    const auto bond_params_data = this->bond_params.constData();

    for (int i = 0; i < nbonds; ++i)
    {
        bond_ks_data[i] = boost::get<3>(bond_params_data[i]);
    }

    return bond_ks;
}

/** Return all of the bond length parameters in bond order for this molecule */
QVector<double> OpenMMMolecule::getBondLengths() const
{
    const int nbonds = this->bond_params.count();

    QVector<double> bond_lengths(nbonds);

    auto bond_lengths_data = bond_lengths.data();
    const auto bond_params_data = this->bond_params.constData();

    for (int i = 0; i < nbonds; ++i)
    {
        bond_lengths_data[i] = boost::get<2>(bond_params_data[i]);
    }

    return bond_lengths;
}

/** Return all of the angle K parameters in angle order for this molecule */
QVector<double> OpenMMMolecule::getAngleKs() const
{
    const int nangs = this->ang_params.count();

    QVector<double> ang_ks(nangs);

    auto ang_ks_data = ang_ks.data();
    const auto ang_params_data = this->ang_params.constData();

    for (int i = 0; i < nangs; ++i)
    {
        ang_ks_data[i] = boost::get<4>(ang_params_data[i]);
    }

    return ang_ks;
}

/** Return all of the angle size parameters in angle order for this molecule */
QVector<double> OpenMMMolecule::getAngleSizes() const
{
    const int nangs = this->ang_params.count();

    QVector<double> ang_sizes(nangs);

    auto ang_sizes_data = ang_sizes.data();
    const auto ang_params_data = this->ang_params.constData();

    for (int i = 0; i < nangs; ++i)
    {
        ang_sizes_data[i] = boost::get<3>(ang_params_data[i]);
    }

    return ang_sizes;
}

/** Return all of the dihedral torsion periodicities in dihedral order
 *  for this molecule
 */
QVector<qint8> OpenMMMolecule::getTorsionPeriodicities() const
{
    const int ndihs = this->dih_params.count();

    QVector<qint8> dih_periodicities(ndihs);

    auto dih_periodicities_data = dih_periodicities.data();
    const auto dih_params_data = this->dih_params.constData();

    for (int i = 0; i < ndihs; ++i)
    {
        dih_periodicities_data[i] = boost::get<4>(dih_params_data[i]);
    }

    return dih_periodicities;
}

/** Return all of the torsion phase parameters for all of the dihedrals
 *  in dihedral order for this molecule
 */
QVector<double> OpenMMMolecule::getTorsionPhases() const
{
    const int ndihs = this->dih_params.count();

    QVector<double> dih_phases(ndihs);

    auto dih_phases_data = dih_phases.data();
    const auto dih_params_data = this->dih_params.constData();

    for (int i = 0; i < ndihs; ++i)
    {
        dih_phases_data[i] = boost::get<5>(dih_params_data[i]);
    }

    return dih_phases;
}

/** Return all of the torsion K values for all of the dihedrals in
 *  dihedral order for this molecule
 */
QVector<double> OpenMMMolecule::getTorsionKs() const
{
    const int ndihs = this->dih_params.count();

    QVector<double> dih_ks(ndihs);

    auto dih_ks_data = dih_ks.data();
    const auto dih_params_data = this->dih_params.constData();

    for (int i = 0; i < ndihs; ++i)
    {
        dih_ks_data[i] = boost::get<6>(dih_params_data[i]);
    }

    return dih_ks;
}

/** Return all CMAP grid values (column-major order, kJ/mol) for all CMAP terms
 *  concatenated. Grid k has getCMAPGridSizes()[k]^2 entries.
 */
QVector<double> OpenMMMolecule::getCMAPGrids() const
{
    const double cmap_k_to_openmm = (SireUnits::kcal_per_mol).to(SireUnits::kJ_per_mol);

    QVector<double> grids;

    for (const auto &cmap : this->cmap_params)
    {
        const auto &param = boost::get<5>(cmap);
        // Apply the same AMBER→OpenMM grid transformation used by OpenMM's
        // amber_file_parser.py: cyclic N/2 shift in both axes with phi↔psi swap.
        // idx = ngrid*((j+ngrid//2)%ngrid)+((i+ngrid//2)%ngrid)
        // where i=phi (outer/slow) and j=psi (inner/fast) in the output.
        const auto flat_in = param.grid().toColumnMajorVector();
        const int N = param.nRows();

        for (int phi = 0; phi < N; ++phi)
        {
            for (int psi = 0; psi < N; ++psi)
            {
                const int src = ((psi + N / 2) % N) * N + ((phi + N / 2) % N);
                grids.append(flat_in[src] * cmap_k_to_openmm);
            }
        }
    }

    return grids;
}

/** Return the grid dimension N for each CMAP torsion (grid is N x N) */
QVector<int> OpenMMMolecule::getCMAPGridSizes() const
{
    QVector<int> sizes;
    sizes.reserve(this->cmap_params.count());

    for (const auto &cmap : this->cmap_params)
    {
        sizes.append(boost::get<5>(cmap).nRows());
    }

    return sizes;
}

/** Return the atom indexes of the atoms in the exceptions, in
 *  exception order for this molecule
 */
QVector<boost::tuple<qint32, qint32>> OpenMMMolecule::getExceptionAtoms() const
{
    const int nexceptions = this->exception_params.count();

    QVector<boost::tuple<qint32, qint32>> exception_atoms(nexceptions);

    auto exception_atoms_data = exception_atoms.data();
    const auto exception_params_data = this->exception_params.constData();

    for (int i = 0; i < nexceptions; ++i)
    {
        exception_atoms_data[i] = std::make_pair(boost::get<0>(exception_params_data[i]),
                                                 boost::get<1>(exception_params_data[i]));
    }

    return exception_atoms;
}

/** Return the pairs of ghost atoms in this molecule that interact but are
 *  not exceptions, in molecule-local indexes. These are computed without a
 *  cutoff, since they are intramolecular.
 */
QVector<boost::tuple<qint32, qint32>> OpenMMMolecule::getGhostPairs() const
{
    QVector<boost::tuple<qint32, qint32>> pairs;

    QSet<qint32> ghost_set = from_ghost_idxs;
    ghost_set.unite(to_ghost_idxs);

    if (ghost_set.count() < 2)
        return pairs;

    QSet<QPair<qint32, qint32>> exceptions;

    for (const auto &param : exception_params)
    {
        const auto atom0 = boost::get<0>(param);
        const auto atom1 = boost::get<1>(param);
        exceptions.insert(qMakePair(std::min(atom0, atom1), std::max(atom0, atom1)));
    }

    // virtual sites are excluded from their parent atom and its other sites
    QHash<qint32, qint32> vs_parent;

    if (has_vs)
    {
        for (int i = 0; i < this->nAtoms(); ++i)
        {
            const auto atom_vs = vs_parents.property(std::to_string(i).c_str()).asAnArray();

            for (int j = 0; j < atom_vs.size(); ++j)
            {
                vs_parent.insert(this->nAtoms() + atom_vs.at(j).asAnInteger(), i);
            }
        }
    }

    // pairs in different bonded fragments keep using the minimum image
    // convention, so stay in the cutoff forces
    QVector<qint32> fragment(this->nAtoms());

    for (int i = 0; i < this->nAtoms(); ++i)
        fragment[i] = i;

    auto find_fragment = [&](qint32 atom)
    {
        while (fragment[atom] != atom)
        {
            fragment[atom] = fragment[fragment[atom]];
            atom = fragment[atom];
        }

        return atom;
    };

    for (const auto &bond : bond_params)
    {
        const auto root0 = find_fragment(boost::get<0>(bond));
        const auto root1 = find_fragment(boost::get<1>(bond));

        if (root0 != root1)
            fragment[root0] = root1;
    }

    auto ghosts = ghost_set.values();
    std::sort(ghosts.begin(), ghosts.end());

    for (int i = 0; i < ghosts.count(); ++i)
    {
        const auto atom0 = ghosts[i];

        for (int j = i + 1; j < ghosts.count(); ++j)
        {
            const auto atom1 = ghosts[j];

            // to and from ghosts never interact
            if ((from_ghost_idxs.contains(atom0) and to_ghost_idxs.contains(atom1)) or
                (to_ghost_idxs.contains(atom0) and from_ghost_idxs.contains(atom1)))
                continue;

            if (exceptions.contains(qMakePair(atom0, atom1)))
                continue;

            const auto parent0 = vs_parent.value(atom0, atom0);
            const auto parent1 = vs_parent.value(atom1, atom1);

            if (parent0 == parent1)
                continue;

            if (find_fragment(parent0) != find_fragment(parent1))
                continue;

            pairs.append(boost::make_tuple(atom0, atom1));
        }
    }

    return pairs;
}

/** Return all of the coulomb intramolecular scale factors (nbscl)
 *  in exception order for this molecule
 */
QVector<double> OpenMMMolecule::getChargeScales() const
{
    const int nexceptions = this->exception_params.count();

    QVector<double> charge_scales(nexceptions);

    auto charge_scales_data = charge_scales.data();
    const auto exception_params_data = this->exception_params.constData();

    for (int i = 0; i < nexceptions; ++i)
    {
        charge_scales_data[i] = boost::get<2>(exception_params_data[i]);
    }

    return charge_scales;
}

/** Return all of the LJ intramolecular scale factors (nbscl)
 *  in exception order for this molecule
 */
QVector<double> OpenMMMolecule::getLJScales() const
{
    const int nexceptions = this->exception_params.count();

    QVector<double> lj_scales(nexceptions);

    auto lj_scales_data = lj_scales.data();
    const auto exception_params_data = this->exception_params.constData();

    for (int i = 0; i < nexceptions; ++i)
    {
        lj_scales_data[i] = boost::get<3>(exception_params_data[i]);
    }

    return lj_scales;
}

////////
//////// Implementation of PerturbableOpenMMMolecule
////////

/** Null constructor */
PerturbableOpenMMMolecule::PerturbableOpenMMMolecule()
    : ConcreteProperty<PerturbableOpenMMMolecule, Property>()
{
}

/** Construct from a passed molecule and map */
PerturbableOpenMMMolecule::PerturbableOpenMMMolecule(const Molecule &mol,
                                                     int start_atom_idx,
                                                     const PropertyMap &map)
    : ConcreteProperty<PerturbableOpenMMMolecule, Property>()
{
    this->operator=(PerturbableOpenMMMolecule(OpenMMMolecule(mol, start_atom_idx, map), map));
}

/** Return whether or not this is null */
bool PerturbableOpenMMMolecule::isNull() const
{
    return perturbed_atoms.isEmpty() and perturbed_bonds.isEmpty() and
           perturbed_angs.isEmpty() and perturbed_dihs.isEmpty() and
           perturbable_constraints.isEmpty();
}

/** Construct from the passed OpenMMMolecule */
PerturbableOpenMMMolecule::PerturbableOpenMMMolecule(const OpenMMMolecule &mol,
                                                     const PropertyMap &map)
    : ConcreteProperty<PerturbableOpenMMMolecule, Property>()
{
    if (mol.perturbed.get() == 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "You cannot construct a PerturbableOpenMMMolecule from an "
                                                "OpenMMMolecule that has not been perturbed!"),
                                            CODELOC);

    auto molecule = mol.atoms.molecule();

    // store the index of the first atom in the OpenMM system
    this->start_atom_idx = mol.start_atom_idx;

    for (int i = 0; i < mol.atoms.count(); ++i)
    {
        perturbed_atoms.append(mol.atoms(i));
    }

    for (const auto &bond : mol.bond_params)
    {
        const auto &atom0 = boost::get<0>(bond);
        const auto &atom1 = boost::get<1>(bond);
        perturbed_bonds.append(SireMM::Bond(perturbed_atoms[atom0], perturbed_atoms[atom1]));
    }

    for (const auto &ang : mol.ang_params)
    {
        const auto &atom0 = boost::get<0>(ang);
        const auto &atom1 = boost::get<1>(ang);
        const auto &atom2 = boost::get<2>(ang);
        perturbed_angs.append(SireMM::Angle(perturbed_atoms[atom0], perturbed_atoms[atom1],
                                            perturbed_atoms[atom2]));
    }

    for (const auto &dih : mol.dih_params)
    {
        const auto &atom0 = boost::get<0>(dih);
        const auto &atom1 = boost::get<1>(dih);
        const auto &atom2 = boost::get<2>(dih);
        const auto &atom3 = boost::get<3>(dih);
        perturbed_dihs.append(SireMM::Dihedral(perturbed_atoms[atom0], perturbed_atoms[atom1],
                                               perturbed_atoms[atom2], perturbed_atoms[atom3]));
    }

    alpha0 = mol.getAlphas();
    alpha1 = mol.perturbed->getAlphas();

    kappa0 = mol.getKappas();
    kappa1 = mol.perturbed->getKappas();

    chg0 = mol.getCharges();
    chg1 = mol.perturbed->getCharges();

    sig0 = mol.getSigmas();
    sig1 = mol.perturbed->getSigmas();

    eps0 = mol.getEpsilons();
    eps1 = mol.perturbed->getEpsilons();

    bond_k0 = mol.getBondKs();
    bond_k1 = mol.perturbed->getBondKs();

    bond_r0 = mol.getBondLengths();
    bond_r1 = mol.perturbed->getBondLengths();

    ang_k0 = mol.getAngleKs();
    ang_k1 = mol.perturbed->getAngleKs();

    ang_t0 = mol.getAngleSizes();
    ang_t1 = mol.perturbed->getAngleSizes();

    tors_k0 = mol.getTorsionKs();
    tors_k1 = mol.perturbed->getTorsionKs();

    tors_periodicity0 = mol.getTorsionPeriodicities();
    tors_periodicity1 = mol.perturbed->getTorsionPeriodicities();

    tors_phase0 = mol.getTorsionPhases();
    tors_phase1 = mol.perturbed->getTorsionPhases();

    charge_scl0 = mol.getChargeScales();
    charge_scl1 = mol.perturbed->getChargeScales();

    exception_atoms = mol.getExceptionAtoms();
    ghost_pair_atoms = mol.getGhostPairs();

    lj_scl0 = mol.getLJScales();
    lj_scl1 = mol.perturbed->getLJScales();

    to_ghost_idxs = mol.to_ghost_idxs;
    from_ghost_idxs = mol.from_ghost_idxs;

    perturbable_constraints = mol.perturbable_constraints;

    is_improper = mol.is_improper;
    is_rest2 = mol.is_rest2;

    // populate the CMAP grid data and atom indices for both end states
    cmap_grid0 = mol.getCMAPGrids();
    cmap_grid1 = mol.perturbed->getCMAPGrids();
    cmap_grid_sizes = mol.getCMAPGridSizes();

    for (const auto &cmap : mol.cmap_params)
    {
        cmap_atoms.append(boost::make_tuple(boost::get<0>(cmap), boost::get<1>(cmap),
                                            boost::get<2>(cmap), boost::get<3>(cmap),
                                            boost::get<4>(cmap)));
    }

    bool fix_perturbable_zero_sigmas = false;

    if (map.specified("fix_perturbable_zero_sigmas"))
    {
        fix_perturbable_zero_sigmas = map["fix_perturbable_zero_sigmas"].value().asABoolean();
    }

    if (fix_perturbable_zero_sigmas)
    {
        const int nats = sig0.count();

        if (sig1.count() != nats)
        {
            throw SireError::program_bug(QObject::tr(
                                             "The number of atoms in the reference (%1) and perturbed (%2) "
                                             "states do not match.")
                                             .arg(nats)
                                             .arg(sig1.count()),
                                         CODELOC);
        }

        const auto *sig0_data = sig0.constData();
        const auto *sig1_data = sig1.constData();

        for (int i = 0; i < nats; ++i)
        {
            if (std::abs(sig0_data[i]) <= 1e-9)
            {
                sig0[i] = sig1_data[i];
                sig0_data = sig0.constData();
            }
            else if (std::abs(sig1_data[i]) <= 1e-9)
            {
                sig1[i] = sig0_data[i];
                sig1_data = sig1.constData();
            }
        }
    }
}

/** Copy constructor */
PerturbableOpenMMMolecule::PerturbableOpenMMMolecule(const PerturbableOpenMMMolecule &other)
    : ConcreteProperty<PerturbableOpenMMMolecule, Property>(other),
      perturbed_atoms(other.perturbed_atoms),
      perturbed_bonds(other.perturbed_bonds),
      perturbed_angs(other.perturbed_angs),
      perturbed_dihs(other.perturbed_dihs),
      alpha0(other.alpha0), alpha1(other.alpha1),
      kappa0(other.kappa0), kappa1(other.kappa1),
      chg0(other.chg0), chg1(other.chg1),
      sig0(other.sig0), sig1(other.sig1),
      eps0(other.eps0), eps1(other.eps1),
      bond_k0(other.bond_k0), bond_k1(other.bond_k1),
      bond_r0(other.bond_r0), bond_r1(other.bond_r1),
      ang_k0(other.ang_k0), ang_k1(other.ang_k1),
      ang_t0(other.ang_t0), ang_t1(other.ang_t1),
      tors_k0(other.tors_k0), tors_k1(other.tors_k1),
      tors_periodicity0(other.tors_periodicity0),
      tors_periodicity1(other.tors_periodicity1),
      tors_phase0(other.tors_phase0), tors_phase1(other.tors_phase1),
      charge_scl0(other.charge_scl0), charge_scl1(other.charge_scl1),
      lj_scl0(other.lj_scl0), lj_scl1(other.lj_scl1),
      to_ghost_idxs(other.to_ghost_idxs), from_ghost_idxs(other.from_ghost_idxs),
      exception_atoms(other.exception_atoms), exception_idxs(other.exception_idxs),
      ghost_pair_atoms(other.ghost_pair_atoms), ghost_pair_idxs(other.ghost_pair_idxs),
      rf_exception_idxs(other.rf_exception_idxs),
      perturbable_constraints(other.perturbable_constraints),
      constraint_idxs(other.constraint_idxs),
      start_atom_idx(other.start_atom_idx),
      is_improper(other.is_improper),
      is_rest2(other.is_rest2),
      cmap_grid0(other.cmap_grid0),
      cmap_grid1(other.cmap_grid1),
      cmap_grid_sizes(other.cmap_grid_sizes),
      cmap_atoms(other.cmap_atoms)
{
}

/** Destructor */
PerturbableOpenMMMolecule::~PerturbableOpenMMMolecule()
{
}

/** Comparison operator */
bool PerturbableOpenMMMolecule::operator==(const PerturbableOpenMMMolecule &other) const
{
    return alpha0 == other.alpha0 and alpha1 == other.alpha1 and
           kappa0 == other.kappa0 and kappa1 == other.kappa1 and
           chg0 == other.chg0 and chg1 == other.chg1 and
           sig0 == other.sig0 and sig1 == other.sig1 and
           eps0 == other.eps0 and eps1 == other.eps1 and
           bond_k0 == other.bond_k0 and bond_k1 == other.bond_k1 and
           bond_r0 == other.bond_r0 and bond_r1 == other.bond_r1 and
           ang_k0 == other.ang_k0 and ang_k1 == other.ang_k1 and
           ang_t0 == other.ang_t0 and ang_t1 == other.ang_t1 and
           tors_k0 == other.tors_k0 and tors_k1 == other.tors_k1 and
           tors_periodicity0 == other.tors_periodicity0 and tors_periodicity1 == other.tors_periodicity1 and
           tors_phase0 == other.tors_phase0 and tors_phase1 == other.tors_phase1 and
           charge_scl0 == other.charge_scl0 and charge_scl1 == other.charge_scl1 and
           lj_scl0 == other.lj_scl0 and lj_scl1 == other.lj_scl1 and
           to_ghost_idxs == other.to_ghost_idxs and from_ghost_idxs == other.from_ghost_idxs and
           exception_atoms == other.exception_atoms and exception_idxs == other.exception_idxs and
           ghost_pair_atoms == other.ghost_pair_atoms and ghost_pair_idxs == other.ghost_pair_idxs and
           rf_exception_idxs == other.rf_exception_idxs and
           perturbable_constraints == other.perturbable_constraints and constraint_idxs == other.constraint_idxs and
           cmap_grid0 == other.cmap_grid0 and cmap_grid1 == other.cmap_grid1 and
           cmap_grid_sizes == other.cmap_grid_sizes and cmap_atoms == other.cmap_atoms;
}

/** Comparison operator */
bool PerturbableOpenMMMolecule::operator!=(const PerturbableOpenMMMolecule &other) const
{
    return not this->operator==(other);
}

PerturbableOpenMMMolecule &PerturbableOpenMMMolecule::operator=(const PerturbableOpenMMMolecule &other)
{
    if (this != &other)
    {
        perturbed_atoms = other.perturbed_atoms;
        perturbed_bonds = other.perturbed_bonds;
        perturbed_angs = other.perturbed_angs;
        perturbed_dihs = other.perturbed_dihs;

        alpha0 = other.alpha0;
        alpha1 = other.alpha1;

        kappa0 = other.kappa0;
        kappa1 = other.kappa1;

        chg0 = other.chg0;
        chg1 = other.chg1;

        sig0 = other.sig0;
        sig1 = other.sig1;

        eps0 = other.eps0;
        eps1 = other.eps1;

        bond_k0 = other.bond_k0;
        bond_k1 = other.bond_k1;

        bond_r0 = other.bond_r0;
        bond_r1 = other.bond_r1;

        ang_k0 = other.ang_k0;
        ang_k1 = other.ang_k1;

        ang_t0 = other.ang_t0;
        ang_t1 = other.ang_t1;

        tors_k0 = other.tors_k0;
        tors_k1 = other.tors_k1;

        tors_periodicity0 = other.tors_periodicity0;
        tors_periodicity1 = other.tors_periodicity1;

        tors_phase0 = other.tors_phase0;
        tors_phase1 = other.tors_phase1;

        charge_scl0 = other.charge_scl0;
        charge_scl1 = other.charge_scl1;

        lj_scl0 = other.lj_scl0;
        lj_scl1 = other.lj_scl1;

        to_ghost_idxs = other.to_ghost_idxs;
        from_ghost_idxs = other.from_ghost_idxs;

        exception_atoms = other.exception_atoms;
        exception_idxs = other.exception_idxs;

        ghost_pair_atoms = other.ghost_pair_atoms;
        ghost_pair_idxs = other.ghost_pair_idxs;
        rf_exception_idxs = other.rf_exception_idxs;

        perturbable_constraints = other.perturbable_constraints;
        constraint_idxs = other.constraint_idxs;

        cmap_grid0 = other.cmap_grid0;
        cmap_grid1 = other.cmap_grid1;
        cmap_grid_sizes = other.cmap_grid_sizes;
        cmap_atoms = other.cmap_atoms;

        Property::operator=(other);
    }

    return *this;
}

const char *PerturbableOpenMMMolecule::typeName()
{
    return "SireOpenMM::PerturbableOpenMMMolecule";
}

const char *PerturbableOpenMMMolecule::what() const
{
    return PerturbableOpenMMMolecule::typeName();
}

QString PerturbableOpenMMMolecule::toString() const
{
    return QString("PerturbableOpenMMMolecule()");
}

PerturbableOpenMMMolecule *PerturbableOpenMMMolecule::clone() const
{
    return new PerturbableOpenMMMolecule(*this);
}

/** Return the alpha parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getAlphas0() const
{
    return this->alpha0;
}

/** Return the alpha parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getAlphas1() const
{
    return this->alpha1;
}

/** Return the kappa parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getKappas0() const
{
    return this->kappa0;
}

/** Return the kappa parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getKappas1() const
{
    return this->kappa1;
}

/** Return the atom charges of the reference state */
QVector<double> PerturbableOpenMMMolecule::getCharges0() const
{
    return this->chg0;
}

/** Return the atom charges of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getCharges1() const
{
    return this->chg1;
}

/** Return the LJ sigma parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getSigmas0() const
{
    return this->sig0;
}

/** Return the LJ sigma parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getSigmas1() const
{
    return this->sig1;
}

/** Return the LJ epsilon parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getEpsilons0() const
{
    return this->eps0;
}

/** Return the LJ epsilon parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getEpsilons1() const
{
    return this->eps1;
}

/** Return the bond k parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getBondKs0() const
{
    return this->bond_k0;
}

/** Return the bond k parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getBondKs1() const
{
    return this->bond_k1;
}

/** Return the bond length parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getBondLengths0() const
{
    return this->bond_r0;
}

/** Return the bond length parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getBondLengths1() const
{
    return this->bond_r1;
}

/** Return the angle k parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getAngleKs0() const
{
    return this->ang_k0;
}

/** Return the angle k parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getAngleKs1() const
{
    return this->ang_k1;
}

/** Return the angle size parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getAngleSizes0() const
{
    return this->ang_t0;
}

/** Return the angle size parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getAngleSizes1() const
{
    return this->ang_t1;
}

/** Return the torsion k parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getTorsionKs0() const
{
    return this->tors_k0;
}

/** Return the torsion k parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getTorsionKs1() const
{
    return this->tors_k1;
}

/** Return the torsion periodicity parameters of the reference state */
QVector<qint8> PerturbableOpenMMMolecule::getTorsionPeriodicities0() const
{
    return this->tors_periodicity0;
}

/** Return the torsion periodicity parameters of the perturbed state */
QVector<qint8> PerturbableOpenMMMolecule::getTorsionPeriodicities1() const
{
    return this->tors_periodicity1;
}

/** Return the torsion phase parameters of the reference state */
QVector<double> PerturbableOpenMMMolecule::getTorsionPhases0() const
{
    return this->tors_phase0;
}

/** Return the torsion phase parameters of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getTorsionPhases1() const
{
    return this->tors_phase1;
}

/** Return the coulomb intramolecular scale factors of the reference state */
QVector<double> PerturbableOpenMMMolecule::getChargeScales0() const
{
    return this->charge_scl0;
}

/** Return the coulomb intramolecular scale factors of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getChargeScales1() const
{
    return this->charge_scl1;
}

/** Return the LJ intramolecular scale factors of the reference state */
QVector<double> PerturbableOpenMMMolecule::getLJScales0() const
{
    return this->lj_scl0;
}

/** Return the LJ intramolecular scale factors of the perturbed state */
QVector<double> PerturbableOpenMMMolecule::getLJScales1() const
{
    return this->lj_scl1;
}

/** Return the indexes of the atoms that are to be ghosted in the
 *  perturbed state
 */
QSet<qint32> PerturbableOpenMMMolecule::getToGhostIdxs() const
{
    return this->to_ghost_idxs;
}

/** Return the indexes of the atoms that were ghosts in the
 *  reference state
 */
QSet<qint32> PerturbableOpenMMMolecule::getFromGhostIdxs() const
{
    return this->from_ghost_idxs;
}

/** Return true if the atom is a ghost atom in the
 *  referenece or perturbed states */
bool PerturbableOpenMMMolecule::isGhostAtom(int atom) const
{
    return from_ghost_idxs.contains(atom) or to_ghost_idxs.contains(atom);
}

/** Return the indices of the atoms in the exceptions */
QVector<boost::tuple<int, int>> PerturbableOpenMMMolecule::getExceptionAtoms() const
{
    return this->exception_atoms;
}

/** Return the global indexes of the exceptions in the non-bonded and
 *  ghost-14 forces
 */
QVector<boost::tuple<int, int>> PerturbableOpenMMMolecule::getExceptionIndicies(const QString &name) const
{
    return this->exception_idxs.value(name);
}

/** Set the global indexes of the exceptions in the non-bonded and
 *  ghost-14 forces
 */
void PerturbableOpenMMMolecule::setExceptionIndicies(const QString &name,
                                                     const QVector<boost::tuple<int, int>> &exception_idxs)
{
    if (exception_idxs.count() != this->exception_atoms.count())
        throw SireError::incompatible_error(QObject::tr(
                                                "The number of exception indicies (%1) does not match the number of exceptions (%2)")
                                                .arg(exception_idxs.count())
                                                .arg(this->exception_atoms.count()),
                                            CODELOC);

    this->exception_idxs.insert(name, exception_idxs);
}

/** Return the molecule-local indices of the interacting ghost/ghost
 *  pairs that aren't exceptions
 */
QVector<boost::tuple<qint32, qint32>> PerturbableOpenMMMolecule::getGhostPairAtoms() const
{
    return this->ghost_pair_atoms;
}

/** Return the global indexes of the ghost/ghost pairs in the non-bonded
 *  and ghost/ghost bond forces
 */
QVector<boost::tuple<qint32, qint32>> PerturbableOpenMMMolecule::getGhostPairIndicies() const
{
    return this->ghost_pair_idxs;
}

/** Set the global indexes of the ghost/ghost pairs in the non-bonded
 *  and ghost/ghost bond forces
 */
void PerturbableOpenMMMolecule::setGhostPairIndicies(const QVector<boost::tuple<qint32, qint32>> &idxs)
{
    if (idxs.count() != this->ghost_pair_atoms.count())
        throw SireError::incompatible_error(QObject::tr(
                                                "The number of ghost pair indicies (%1) does not match the number of ghost pairs (%2)")
                                                .arg(idxs.count())
                                                .arg(this->ghost_pair_atoms.count()),
                                            CODELOC);

    this->ghost_pair_idxs = idxs;
}

/** Return the exceptions that are normal pairs in either end state, as
 *  their index in the exceptions and in the exception reaction field force
 */
QVector<boost::tuple<qint32, qint32>> PerturbableOpenMMMolecule::getRFExceptionIndicies() const
{
    return this->rf_exception_idxs;
}

/** Set the exceptions that are normal pairs in either end state, as
 *  their index in the exceptions and in the exception reaction field force
 */
void PerturbableOpenMMMolecule::setRFExceptionIndicies(const QVector<boost::tuple<qint32, qint32>> &idxs)
{
    for (const auto &idx : idxs)
    {
        if (boost::get<0>(idx) < 0 or boost::get<0>(idx) >= this->exception_atoms.count())
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid exception index %1 for a molecule with %2 exceptions")
                                               .arg(boost::get<0>(idx))
                                               .arg(this->exception_atoms.count()),
                                           CODELOC);
    }

    this->rf_exception_idxs = idxs;
}

/** Set the indexes of perturbable constraints in the System */
void PerturbableOpenMMMolecule::setConstraintIndicies(const QVector<qint32> &idxs)
{
    if (idxs.count() != perturbable_constraints.count())
        throw SireError::incompatible_error(QObject::tr(
                                                "The number of constraint indicies (%1) does not match the number of constraints (%2)")
                                                .arg(idxs.count())
                                                .arg(perturbable_constraints.count()),
                                            CODELOC);

    this->constraint_idxs = idxs;
}

/** Return the indicies of the perturbable constraints */
QVector<qint32> PerturbableOpenMMMolecule::getConstraintIndicies() const
{
    return this->constraint_idxs;
}

/** Return the atom indexes of all of the constraints, with
 *  the constraint lengths at the two end states, in the order
 *  they appear in this molecule
 */
QVector<boost::tuple<qint32, qint32, double, double>>
PerturbableOpenMMMolecule::getPerturbableConstraintsWithAtoms() const
{
    return perturbable_constraints;
}

/** Return three arrays containing the constraint indexes, and the
 *  reference and perturbed values of the constraint lengths
 */
boost::tuple<QVector<qint32>, QVector<double>, QVector<double>>
PerturbableOpenMMMolecule::getPerturbableConstraints() const
{
    const int nconstraints = this->constraint_idxs.count();

    if (nconstraints == 0)
    {
        return boost::make_tuple(QVector<qint32>(), QVector<double>(), QVector<double>());
    }

    QVector<double> r0, r1;
    QVector<qint32> idxs;

    r0.reserve(nconstraints);
    r1.reserve(nconstraints);
    idxs.reserve(nconstraints);

    for (int i = 0; i < nconstraints; ++i)
    {
        const auto &idx = this->constraint_idxs[i];

        if (idx >= 0)
        {
            idxs.append(idx);

            const auto &constraint = this->perturbable_constraints[i];

            r0.append(boost::get<2>(constraint));
            r1.append(boost::get<3>(constraint));
        }
    }

    return boost::make_tuple(idxs, r0, r1);
}

/** Return the atoms which are perturbed, in the order they are
 *  set in this perturbation
 */
QList<Atom> PerturbableOpenMMMolecule::atoms() const
{
    return perturbed_atoms;
}

/** Return the bonds which are perturbed, in the order they are
 *  set in this perturbation
 */
QList<Bond> PerturbableOpenMMMolecule::bonds() const
{
    return perturbed_bonds;
}

/** Return the angles which are perturbed, in the order they are
 *  set in this perturbation
 */
QList<Angle> PerturbableOpenMMMolecule::angles() const
{
    return perturbed_angs;
}

/** Return the torsions which are perturbed, in the order they are
 *  set in this perturbation. Note that this include both the
 *  normal dihedrals and the improper torsions (openmm internally
 *  treats them the same)
 */
QList<Dihedral> PerturbableOpenMMMolecule::torsions() const
{
    return perturbed_dihs;
}

/** Return the improper flag vector for the perturbed dihedrals */
QVector<bool> PerturbableOpenMMMolecule::getIsImproper() const
{
    return is_improper;
}

/** Return the 5-atom indices (molecule-local) for each CMAP torsion,
 *  in the same order as getCMAPGridSizes(). Used for REST2 scaling.
 */
QVector<boost::tuple<qint32, qint32, qint32, qint32, qint32>>
PerturbableOpenMMMolecule::getCMAPAtoms() const
{
    return cmap_atoms;
}

/** Return flat concatenated CMAP grid values for state 0 (column-major, kJ/mol) */
const QVector<double> &PerturbableOpenMMMolecule::getCMAPGrids0() const
{
    return cmap_grid0;
}

/** Return flat concatenated CMAP grid values for state 1 (column-major, kJ/mol) */
const QVector<double> &PerturbableOpenMMMolecule::getCMAPGrids1() const
{
    return cmap_grid1;
}

/** Return the grid dimension N for each CMAP torsion (grid is N x N) */
const QVector<int> &PerturbableOpenMMMolecule::getCMAPGridSizes() const
{
    return cmap_grid_sizes;
}

/** Return the index of the first atom in the Sire system */
int PerturbableOpenMMMolecule::getStartAtomIdx() const
{
    return start_atom_idx;
}

/** Whether the atom is in the REST2 region. */
bool PerturbableOpenMMMolecule::isRest2(int atom) const
{
    return is_rest2[atom];
}
