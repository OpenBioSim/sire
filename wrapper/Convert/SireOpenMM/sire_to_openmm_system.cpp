#include "sire_openmm.h"

#include <OpenMM.h>

#include "SireStream/datastream.h"
#include "SireStream/shareddatastream.h"

#include "SireSystem/forcefieldinfo.h"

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
#include "SireMM/anglerestraints.h"
#include "SireMM/atomljs.h"
#include "SireMM/bondrestraints.h"
#include "SireMM/boreschrestraints.h"
#include "SireMM/cmapparameter.h"
#include "SireMM/dihedralrestraints.h"
#include "SireMM/flatbottombondrestraints.h"
#include "SireMM/inversebondrestraints.h"
#include "SireMM/morsepotentialrestraints.h"
#include "SireMM/positionalrestraints.h"
#include "SireMM/rmsdrestraints.h"
#include "SireMM/selectorbond.h"

#include "SireVol/periodicbox.h"
#include "SireVol/triclinicbox.h"

#include "SireCAS/lambdaschedule.h"

#include "SireMaths/maths.h"
#include "SireMaths/vector.h"

#include "SireBase/console.h"
#include "SireBase/generalunitproperty.h"
#include "SireBase/lengthproperty.h"
#include "SireBase/parallel.h"
#include "SireBase/propertylist.h"

#include "SireUnits/units.h"

#include "SireError/errors.h"

#include "tostring.h"

#include "openmmmolecule.h"
#include "pyqm.h"

#include <QDebug>

#ifdef SIRE_USE_CUPOTENTIAL
#include "nvopenmm/NonbondedForce.h"
#endif

using SireBase::PropertyMap;
using SireCAS::LambdaSchedule;
using SireMol::Molecule;
using SireMol::MolNum;
using SireMol::SelectorMol;
using SireSystem::ForceFieldInfo;

using namespace SireOpenMM;

/** Return the OpenMM particle index of the restrained atom at 'atom_idx',
 *  raising an exception if it is outside the system.
 */
int _to_real_atom(qint64 atom_idx, const QVector<int> &real_atoms)
{
    if (atom_idx < 0 or atom_idx >= real_atoms.count())
        throw SireError::invalid_index(QObject::tr(
                                           "Restraint atom index %1 is out of range for a system "
                                           "with %2 atoms.")
                                           .arg(atom_idx)
                                           .arg(real_atoms.count()),
                                       CODELOC);

    return real_atoms[atom_idx];
}

/** Add all of the Boresch restraints from 'restraints' to the
 *  passed systen, which is being acted on by the passed LambdaLever.
 *  The number of real (non-anchor) atoms in the OpenMM::System is 'natoms'
 */
void _add_boresch_restraints(const SireMM::BoreschRestraints &restraints,
                             OpenMM::System &system, LambdaLever &lambda_lever,
                             int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    // energy expression of the Boresch restraint, which acts over
    // six atoms - this is a set of
    // one distance restraint, two angle restraints and three
    // torsion restraints between the three receptor (particles 0 to 2)
    // and three ligand atoms (particles 3 to 5)
    //
    // r is | Ligand1 - Receptor1 | = distance(P1, P4)
    // thetaA = angle(R2, R1, L1) = angle(P2, P1, P4)
    // thetaB = angle(R1, L1, L2) = angle(P1, P4, P5)
    // phiA = dihedral(R3, R2, R1, L1) = dihedral(P3, P2, P1, P4)
    // phiB = dihedral(R2, R1, L1, L2) = dihedral(P2, P1, P4, P5)
    // phiC = dihedral(R1, L1, L2, L3) = dihedral(P1, P4, P5, P6)
    //
    // Then the energies are
    //
    // e_restraint = rho * (e_bond + e_angle + e_torsion)
    // e_bond = kr (r - r0)^2
    // e_torsion_i = k_phi_i (min(dphi_i, 2pi-dphi_i))^2 where
    // dphi_i = abs(phi_i - phi0_i)
    //
    // The two angle terms use one of two functional forms, selected by
    // restraints.anglePotential():
    //
    // "harmonic" (default): e_angle_i = ktheta_i (theta_i - theta0_i)^2
    //
    // "restricted_bending": e_angle_i = ktheta_i * (cos(theta_i) - cos(theta0_i))^2 / sin(theta_i)^2
    //   (see the GROMACS manual, "Restricted Bending Potential"). The
    //   sin(theta)^2 denominator diverges as theta approaches 0 or pi,
    //   preventing the restraint angle from ever reaching the Boresch
    //   collinearity singularity, unlike the harmonic form which only
    //   penalises deviation from theta0 with no protection near the poles.
    //   To leading order in a large-force-constant expansion around theta0
    //   (away from the poles) this form has the same local curvature as
    //   the harmonic form with the same ktheta, so no change is needed to
    //   the analytic standard state correction formula.
    //
    // restraints.restraintLever() selects how these terms are grouped into
    // lambda-addressable OpenMM Forces:
    //
    // "combined" (default): all six terms (distance, two angles, three
    //   dihedrals) share a single scale factor 'rho', in a single Force,
    //   registered under 'restraints.name()'.
    //
    // "split": the distance and two angle terms share one scale factor,
    //   in a Force registered under 'restraints.name() + "_distance_angle"';
    //   the three dihedral terms share a second, independent scale factor,
    //   in a Force registered under 'restraints.name() + "_dihedral"'. This
    //   allows the two groups to be turned on according to different lambda
    //   schedule equations (e.g. to reproduce the RXRX protocol's staged
    //   restraint turn-on).
    //
    // The restricted_bending sin(theta)^2 denominator is regularised with a
    // small constant (sin_reg) so that the term stays finite as theta
    // approaches 0 or pi. This matters because OpenMM always evaluates the
    // full energy expression, even when the restraint is scaled off (rho=0):
    // with a bare 1/sin(theta)^2, an unrestrained angle reaching collinearity
    // gives inf, and rho*inf = 0*inf = NaN. This is exactly the regime the
    // "split" restraint_lever visits, where the distance/angle group is held
    // at rho=0 for a whole stage while its two Boresch angles are unrestrained
    // (unlike GROMACS, where an inactive term is simply absent from the
    // Hamiltonian). sin_reg is negligible when the restraint is active (theta
    // is then held near theta0, away from the poles, where sin(theta)^2 ~ 1),
    // but makes the scaled-off term finite so that 0*finite = 0 rather than
    // 0*inf = NaN. The harmonic form has no denominator and so needs no
    // regularisation.
    const QString angle_terms =
        restraints.anglePotential() == "restricted_bending"
            ? QString("e_angle_A=ktheta_A*(cos(theta_A)-cos(theta0_A))^2/(sin(theta_A)^2+sin_reg);"
                      "e_angle_B=ktheta_B*(cos(theta_B)-cos(theta0_B))^2/(sin(theta_B)^2+sin_reg);"
                      "sin_reg=1e-6;")
            : QString("e_angle_B=ktheta_B*(theta_B-theta0_B)^2;"
                      "e_angle_A=ktheta_A*(theta_A-theta0_A)^2;");

    const QString distance_angle_expression =
        QString("rho*(e_bond + e_angle_A + e_angle_B);"
                "e_bond=kr*(r-r0)^2;%1"
                "theta_B=angle(p1, p4, p5);"
                "theta_A=angle(p2, p1, p4);"
                "r=distance(p1, p4);")
            .arg(angle_terms);

    const QString dihedral_expression =
        QString("rho*(e_torsion_A + e_torsion_B + e_torsion_C);"
                "e_torsion_C=kphi_C*(min(dphi_C, two_pi-dphi_C))^2;"
                "e_torsion_B=kphi_B*(min(dphi_B, two_pi-dphi_B))^2;"
                "e_torsion_A=kphi_A*(min(dphi_A, two_pi-dphi_A))^2;"
                "dphi_C=abs(phi_C-phi0_C);"
                "dphi_B=abs(phi_B-phi0_B);"
                "dphi_A=abs(phi_A-phi0_A);"
                "two_pi=6.283185307179586;"
                "phi_C=dihedral(p1, p4, p5, p6);"
                "phi_B=dihedral(p2, p1, p4, p5);"
                "phi_A=dihedral(p3, p2, p1, p4);");

    const QString combined_expression =
        QString("rho*(e_bond + e_angle_A + e_angle_B + e_torsion_A + e_torsion_B + e_torsion_C);"
                "e_bond=kr*(r-r0)^2;%1"
                "e_torsion_C=kphi_C*(min(dphi_C, two_pi-dphi_C))^2;"
                "e_torsion_B=kphi_B*(min(dphi_B, two_pi-dphi_B))^2;"
                "e_torsion_A=kphi_A*(min(dphi_A, two_pi-dphi_A))^2;"
                "dphi_C=abs(phi_C-phi0_C);"
                "dphi_B=abs(phi_B-phi0_B);"
                "dphi_A=abs(phi_A-phi0_A);"
                "two_pi=6.283185307179586;"
                "phi_C=dihedral(p1, p4, p5, p6);"
                "phi_B=dihedral(p2, p1, p4, p5);"
                "phi_A=dihedral(p3, p2, p1, p4);"
                "theta_B=angle(p1, p4, p5);"
                "theta_A=angle(p2, p1, p4);"
                "r=distance(p1, p4);")
            .arg(angle_terms);

    const bool split_lever = restraints.restraintLever() == "split";

    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / SireUnits::nanometer2);
    const double internal_to_ktheta = (1 * SireUnits::kcal_per_mol / (SireUnits::radian2)).to(SireUnits::kJ_per_mol / SireUnits::radian2);

    // Create and register a CustomCompoundBondForce for 'restraints', with
    // the passed name, energy expression and per-bond parameter names.
    auto make_force = [&](const QString &name, const QString &expression,
                          const QStringList &param_names)
    {
        auto *ff = new OpenMM::CustomCompoundBondForce(6, expression.toStdString());
        ff->setName("BoreschRestraintForce");

        for (const auto &param_name : param_names)
        {
            ff->addPerBondParameter(param_name.toStdString());
        }

        ff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

        ff->setForceGroup(force_group_counter);
        lambda_lever.addRestraintIndex(name, system.addForce(ff));
        lambda_lever.setRestraintForceGroup(name, force_group_counter++);

        return ff;
    };

    OpenMM::CustomCompoundBondForce *restraintff = nullptr;
    OpenMM::CustomCompoundBondForce *distance_angle_ff = nullptr;
    OpenMM::CustomCompoundBondForce *dihedral_ff = nullptr;

    if (split_lever)
    {
        distance_angle_ff = make_force(restraints.name() + "_distance_angle",
                                       distance_angle_expression,
                                       {"rho", "kr", "r0", "ktheta_A", "theta0_A",
                                        "ktheta_B", "theta0_B"});

        dihedral_ff = make_force(restraints.name() + "_dihedral",
                                 dihedral_expression,
                                 {"rho", "kphi_A", "phi0_A", "kphi_B", "phi0_B",
                                  "kphi_C", "phi0_C"});
    }
    else
    {
        restraintff = make_force(
            restraints.name(),
            combined_expression,
            {"rho", "kr", "r0", "ktheta_A", "theta0_A", "ktheta_B", "theta0_B",
             "kphi_A", "phi0_A", "kphi_B", "phi0_B", "kphi_C", "phi0_C"});
    }

    for (const auto &restraint : restraints.restraints())
    {
        if (restraint.isNull())
            continue;

        std::vector<int> particles;
        particles.resize(6);

        for (int i = 0; i < 3; ++i)
        {
            particles[i] = _to_real_atom(restraint.receptorAtoms()[i], real_atoms);
            particles[i + 3] = _to_real_atom(restraint.ligandAtoms()[i], real_atoms);

            if (particles[i] < 0 or particles[i] >= natoms or
                particles[i + 3] < 0 or particles[i + 3] >= natoms)
            {
                throw SireError::invalid_index(QObject::tr(
                                                   "Invalid particle indicies (ligand=%1, receptor=2) "
                                                   "for a Boresch restraint for %3 atoms.")
                                                   .arg(Sire::toString(restraint.ligandAtoms()))
                                                   .arg(Sire::toString(restraint.receptorAtoms()))
                                                   .arg(natoms),
                                               CODELOC);
            }
        }

        const double kr = restraint.kr().value() * internal_to_k;
        const double r0 = restraint.r0().value() * internal_to_nm;
        const double ktheta_A = restraint.ktheta()[0].value() * internal_to_ktheta;
        const double theta0_A = restraint.theta0()[0].value(); // already in radians
        const double ktheta_B = restraint.ktheta()[1].value() * internal_to_ktheta;
        const double theta0_B = restraint.theta0()[1].value();
        const double kphi_A = restraint.kphi()[0].value() * internal_to_ktheta;
        const double phi0_A = restraint.phi0()[0].value();
        const double kphi_B = restraint.kphi()[1].value() * internal_to_ktheta;
        const double phi0_B = restraint.phi0()[1].value();
        const double kphi_C = restraint.kphi()[2].value() * internal_to_ktheta;
        const double phi0_C = restraint.phi0()[2].value();

        if (split_lever)
        {
            distance_angle_ff->addBond(
                particles, {1.0, kr, r0, ktheta_A, theta0_A, ktheta_B, theta0_B});

            dihedral_ff->addBond(
                particles, {1.0, kphi_A, phi0_A, kphi_B, phi0_B, kphi_C, phi0_C});
        }
        else
        {
            restraintff->addBond(particles, {1.0, kr, r0, ktheta_A, theta0_A, ktheta_B,
                                             theta0_B, kphi_A, phi0_A, kphi_B, phi0_B,
                                             kphi_C, phi0_C});
        }
    }
}

/** Add all of the bond restraints from 'restraints' to the passed
 *  system, which is acted on by the passed LambdaLever. The number
 *  of real (non-anchor) atoms in the OpenMM::System is 'natoms'
 */
void _add_bond_restraints(const SireMM::BondRestraints &restraints,
                          OpenMM::System &system, LambdaLever &lambda_lever,
                          int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    if (restraints.hasCentroidRestraints())
    {
        throw SireError::unsupported(QObject::tr(
                                         "Centroid bond restraints aren't yet supported..."),
                                     CODELOC);
    }

    // energy expression of a harmonic bond potential, scaled by rho
    const auto energy_expression = QString(
                                       "rho*k*delta*delta;"
                                       "delta=(r-r0)")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomBondForce(energy_expression);
    restraintff->setName("BondRestraintForce");

    restraintff->addPerBondParameter("rho");
    restraintff->addPerBondParameter("k");
    restraintff->addPerBondParameter("r0");

    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const auto atom_restraints = restraints.atomRestraints();

    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer2));

    std::vector<double> custom_params = {1.0, 0.0, 0.0};

    for (const auto &restraint : atom_restraints)
    {
        int atom0_index = _to_real_atom(restraint.atom0(), real_atoms);
        int atom1_index = _to_real_atom(restraint.atom1(), real_atoms);

        if (atom0_index < 0 or atom0_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom0_index)
                                               .arg(natoms),
                                           CODELOC);

        if (atom1_index < 0 or atom1_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom1_index)
                                               .arg(natoms),
                                           CODELOC);

        custom_params[0] = 1.0;                                     // rho - always equal to 1 (scaled by lever)
        custom_params[1] = restraint.k().value() * internal_to_k;   // k
        custom_params[2] = restraint.r0().value() * internal_to_nm; // rb

        restraintff->addBond(atom0_index, atom1_index, custom_params);
    }
}

void _add_inverse_bond_restraints(const SireMM::InverseBondRestraints &restraints,
                                  OpenMM::System &system, LambdaLever &lambda_lever,
                                  int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    if (restraints.hasCentroidRestraints())
    {
        throw SireError::unsupported(QObject::tr(
                                         "Centroid bond restraints aren't yet supported..."),
                                     CODELOC);
    }

    const auto energy_expression = QString(
                                       "rho*k*delta*delta*step;"
                                       "delta=(r-r0);"
                                       "step=max(0,min(1,(r0 - r)))")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomBondForce(energy_expression);
    restraintff->setName("InverseBondRestraintForce");

    restraintff->addPerBondParameter("rho");
    restraintff->addPerBondParameter("k");
    restraintff->addPerBondParameter("r0");

    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const auto atom_restraints = restraints.atomRestraints();

    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer2));

    auto cljff = lambda_lever.getForce<OpenMM::NonbondedForce>("clj", system);

    std::vector<double> custom_params = {1.0, 0.0, 0.0};

    for (const auto &restraint : atom_restraints)
    {
        int atom0_index = _to_real_atom(restraint.atom0(), real_atoms);
        int atom1_index = _to_real_atom(restraint.atom1(), real_atoms);

        if (atom0_index < 0 or atom0_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom0_index)
                                               .arg(natoms),
                                           CODELOC);

        if (atom1_index < 0 or atom1_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom1_index)
                                               .arg(natoms),
                                           CODELOC);

        custom_params[0] = 1.0;                                     // rho - always equal to 1 (scaled by lever)
        custom_params[1] = restraint.k().value() * internal_to_k;   // k
        custom_params[2] = restraint.r0().value() * internal_to_nm; // rb

        restraintff->addBond(atom0_index, atom1_index, custom_params);
    }
}

/** Add all of the flat-bottomed bond restraints from 'restraints' to the
 *  passed system, which is acted on by the passed LambdaLever. The number
 *  of real (non-anchor) atoms in the OpenMM::System is 'natoms'
 */
void _add_flat_bottom_bond_restraints(const SireMM::FlatBottomBondRestraints &restraints,
                                      OpenMM::System &system, LambdaLever &lambda_lever,
                                      int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    if (restraints.hasCentroidRestraints())
    {
        throw SireError::unsupported(QObject::tr(
                                         "Centroid flat-bottomed bond restraints aren't yet supported..."),
                                     CODELOC);
    }

    // harmonic outside of the flat-bottom region r0 +/- rfb, scaled by rho
    const auto energy_expression = QString(
                                       "rho*k*delta*delta;"
                                       "delta=max(0, abs(r-r0)-rfb)")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomBondForce(energy_expression);
    restraintff->setName("FlatBottomBondRestraintForce");

    restraintff->addPerBondParameter("rho");
    restraintff->addPerBondParameter("k");
    restraintff->addPerBondParameter("r0");
    restraintff->addPerBondParameter("rfb");

    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const auto atom_restraints = restraints.atomRestraints();

    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer2));

    std::vector<double> custom_params = {1.0, 0.0, 0.0, 0.0};

    for (const auto &restraint : atom_restraints)
    {
        int atom0_index = _to_real_atom(restraint.atom0(), real_atoms);
        int atom1_index = _to_real_atom(restraint.atom1(), real_atoms);

        if (atom0_index < 0 or atom0_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom0_index)
                                               .arg(natoms),
                                           CODELOC);

        if (atom1_index < 0 or atom1_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom1_index)
                                               .arg(natoms),
                                           CODELOC);

        custom_params[0] = 1.0;                                      // rho - always equal to 1 (scaled by lever)
        custom_params[1] = restraint.k().value() * internal_to_k;    // k
        custom_params[2] = restraint.r0().value() * internal_to_nm;  // r0
        custom_params[3] = restraint.rfb().value() * internal_to_nm; // rfb

        restraintff->addBond(atom0_index, atom1_index, custom_params);
    }
}

/** Add all of the morse potential restraints from 'restraints' to the passed
 *  system, which is acted on by the passed LambdaLever.
 */
void _add_morse_potential_restraints(const SireMM::MorsePotentialRestraints &restraints,
                                     OpenMM::System &system, LambdaLever &lambda_lever,
                                     int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    if (restraints.hasCentroidRestraints())
    {
        throw SireError::unsupported(QObject::tr(
                                         "Centroid bond restraints aren't yet supported..."),
                                     CODELOC);
    }

    const auto energy_expression = QString(
                                       "e_total;"
                                       "e_total = rho * e_morse + e_repulsion;"
                                       "e_morse = de * (1 - exp(-alpha * delta))^2;"
                                       "e_repulsion = e_rep * (r_sigma / r)^r_pow;"
                                       "alpha = sqrt(k / (2 * de));"
                                       "delta = (r - r0)")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomBondForce(energy_expression);
    restraintff->setName("MorsePotentialRestraintForce");

    restraintff->addPerBondParameter("rho");
    restraintff->addPerBondParameter("k");
    restraintff->addPerBondParameter("r0");
    restraintff->addPerBondParameter("de");
    restraintff->addPerBondParameter("e_rep");
    restraintff->addPerBondParameter("r_sigma");
    restraintff->addPerBondParameter("r_pow");
    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const auto atom_restraints = restraints.atomRestraints();
    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer2));
    const double internal_to_de = (1 * SireUnits::kcal_per_mol).to(SireUnits::kJ_per_mol);

    std::vector<double> custom_params = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    for (const auto &restraint : atom_restraints)
    {
        int atom0_index = _to_real_atom(restraint.atom0(), real_atoms);
        int atom1_index = _to_real_atom(restraint.atom1(), real_atoms);

        if (atom0_index < 0 or atom0_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom0_index)
                                               .arg(natoms),
                                           CODELOC);

        if (atom1_index < 0 or atom1_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom1_index)
                                               .arg(natoms),
                                           CODELOC);

        custom_params[0] = 1.0;                                     // rho - always equal to 1 (scaled by lever)
        custom_params[1] = restraint.k().value() * internal_to_k;   // k
        custom_params[2] = restraint.r0().value() * internal_to_nm; // r0
        custom_params[3] = restraint.de().value() * internal_to_de; // de
        custom_params[4] = 41.84;                                   // e_rep (kJ/mol)
        custom_params[5] = 0.025;                                   // r_sigma (nm)
        custom_params[6] = 12;                                      // r_pow

        restraintff->addBond(atom0_index, atom1_index, custom_params);
    }
}

/** Add all of the positional restraints from 'restraints' to the passed
 *  system, which is acted on by the passed LambdaLever. All of the
 *  existing anchor atoms are in 'anchor_coords', which this function
 *  will add to if any more need adding. The number of real (non-anchor)
 *  atoms in the OpenMM::System is 'natoms'
 */
void _add_positional_restraints(const SireMM::PositionalRestraints &restraints,
                                OpenMM::System &system, LambdaLever &lambda_lever,
                                std::vector<OpenMM::Vec3> &anchor_coords,
                                int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    if (restraints.hasCentroidRestraints())
    {
        throw SireError::unsupported(QObject::tr(
                                         "Centroid positional restraints aren't yet supported..."),
                                     CODELOC);
    }

    // energy expression of a flat-bottom well potential, scaled by rho
    const auto energy_expression = QString(
                                       "rho*k*step(delta)*delta*delta;"
                                       "delta=(r-rb)")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomBondForce(energy_expression);
    restraintff->setName("PositionalRestraintForce");

    restraintff->addPerBondParameter("rho");
    restraintff->addPerBondParameter("k");
    restraintff->addPerBondParameter("rb");

    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const auto atom_restraints = restraints.atomRestraints();

    anchor_coords.reserve(anchor_coords.size() + atom_restraints.count());

    auto to_vec3 = [](const SireMaths::Vector &coords)
    {
        const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);

        return OpenMM::Vec3(internal_to_nm * coords.x(),
                            internal_to_nm * coords.y(),
                            internal_to_nm * coords.z());
    };

    QVector<SireMaths::Vector> anchor_idxs;

    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer2));

    auto cljff = lambda_lever.getForce<OpenMM::NonbondedForce>("clj", system);
    auto ghost_ghostff = lambda_lever.getForce<OpenMM::CustomNonbondedForce>("ghost/ghost", system);
    auto ghost_nonghostff = lambda_lever.getForce<OpenMM::CustomNonbondedForce>("ghost/non-ghost", system);

    std::vector<double> custom_params = {1.0, 0.0, 0.0};
    // Null parameters for anchor particles added to the ghost forces {q, half_sigma, two_sqrt_epsilon, alpha, kappa}
    std::vector<double> custom_clj_params = {0.0, 0.0, 0.0, 0.0, 0.0};

    // we need to add all of the positions as anchor particles
    for (const auto &restraint : atom_restraints)
    {
        int atom_index = _to_real_atom(restraint.atom(), real_atoms);

        if (atom_index < 0 or atom_index >= natoms)
            throw SireError::invalid_index(QObject::tr(
                                               "Invalid particle index! %1 from %2")
                                               .arg(atom_index)
                                               .arg(natoms),
                                           CODELOC);

        // find the anchor at this position
        int anchor_index = anchor_idxs.indexOf(restraint.position());

        if (anchor_index != -1)
        {
            anchor_index += natoms;
        }
        else if (anchor_index == -1)
        {
            // doesn't exist - create it as a massless particle
            // (won't be moved)
            anchor_index = system.addParticle(0.0);
            anchor_coords.push_back(to_vec3(restraint.position()));
            anchor_idxs.append(restraint.position());

            // add a null particle to the nonbonded forces
            if (cljff != 0)
            {
                cljff->addParticle(0, 0, 0);
            }

            if (ghost_ghostff != 0)
            {
                ghost_ghostff->addParticle(custom_clj_params);
            }

            if (ghost_nonghostff != 0)
            {
                ghost_nonghostff->addParticle(custom_clj_params);
            }
        }

        custom_params[0] = 1.0;                                     // rho - always equal to 1 (scaled by lever)
        custom_params[1] = restraint.k().value() * internal_to_k;   // k
        custom_params[2] = restraint.r0().value() * internal_to_nm; // rb

        if (cljff != 0)
        {
            // make sure to exclude interactions between
            // the atom being positionally restrained and
            // the anchor
            cljff->addException(anchor_index, atom_index, 0, 0, 0, true);
        }

        if (ghost_ghostff != 0)
        {
            // make sure to exclude interactions between
            // the atom being positionally restrained and
            // the anchor
            ghost_ghostff->addExclusion(anchor_index, atom_index);
        }

        if (ghost_nonghostff != 0)
        {
            // make sure to exclude interactions between
            // the atom being positionally restrained and
            // the anchor
            ghost_nonghostff->addExclusion(anchor_index, atom_index);
        }

        restraintff->addBond(anchor_index, atom_index, custom_params);
    }
}

void _add_rmsd_restraints(const SireMM::RMSDRestraints &restraints,
                          OpenMM::System &system, LambdaLever &lambda_lever,
                          int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    // Internal functions to convert to OpenMM units
    const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);
    const double internal_to_k = (1 * SireUnits::kcal_per_mol / (SireUnits::angstrom2)).to(SireUnits::kJ_per_mol / (SireUnits::nanometer2));

    // Function to convert SireMaths::Vector to OpenMM::Vec3
    auto to_vec3 = [](const SireMaths::Vector &coords)
    {
        const double internal_to_nm = (1 * SireUnits::angstrom).to(SireUnits::nanometer);

        return OpenMM::Vec3(internal_to_nm * coords.x(),
                            internal_to_nm * coords.y(),
                            internal_to_nm * coords.z());
    };

    // Count the number of existing RMSD forces in the system
    std::vector<OpenMM::Force *> forces;

    for (int i = 0; i < system.getNumForces(); ++i)
    {
        forces.push_back(&system.getForce(i));
    }

    int n_CVForces = 0;

    for (auto *force : forces)
    {
        if (dynamic_cast<OpenMM::CustomCVForce *>(force))
        {
            n_CVForces++;
        }
    }

    // Apply RMSD restraining potential using OpenMM::CustomCVForce
    const auto atom_restraints = restraints.restraints();
    for (const auto &restraint : atom_restraints)
    {
        // Define unique parameter names for rho, k and rmsd_b
        std::string rho_unique = "rho_" + std::to_string(n_CVForces);
        std::string k_unique = "k_" + std::to_string(n_CVForces);
        std::string rmsd_b_unique = "rmsd_b_" + std::to_string(n_CVForces);
        // Unique CV name
        std::string rmsd_unique = "rmsd_" + std::to_string(n_CVForces);

        // energy expression of a flat-bottom well potential, scaled by rho
        const auto energy_expression = rho_unique + "*" + k_unique + "*step(delta)*delta*delta;" +
                                       "delta=(" + rmsd_unique + "-" + rmsd_b_unique + ")";

        double k = restraint.k().value() * internal_to_k;
        double r0 = restraint.r0().value() * internal_to_nm;

        // Extract indices of atoms to be restrained
        const int n_particles = restraint.atoms().size();
        std::vector<int> particles;
        particles.resize(n_particles);

        for (int i = 0; i < n_particles; ++i)
        {
            particles[i] = _to_real_atom(restraint.atoms()[i], real_atoms);
        }

        // Extract reference positions and convert to correct units
        std::vector<OpenMM::Vec3> referencePositions;
        const int n_total = restraint.ref_positions().size();
        referencePositions.resize(n_total);

        for (int i = 0; i < n_total; ++i)
        {
            referencePositions[i] = to_vec3(restraint.ref_positions()[i]);
        }

        auto *restraintff = new OpenMM::CustomCVForce(energy_expression);
        restraintff->setName("RMSDRestraintForce");

        restraintff->addGlobalParameter(rho_unique, 1.0);
        restraintff->addGlobalParameter(k_unique, k);
        restraintff->addGlobalParameter(rmsd_b_unique, r0);

        auto *rmsdCV = new OpenMM::RMSDForce(referencePositions, particles);
        restraintff->addCollectiveVariable(rmsd_unique, rmsdCV);

        // All sub-restraints with the same name share a single force group so
        // that one getState(groups=...) call sums their energies correctly.
        int grp = lambda_lever.getForceGroup(restraints.name());
        if (grp < 0)
        {
            grp = force_group_counter++;
        }
        restraintff->setForceGroup(grp);
        lambda_lever.addRestraintIndex(restraints.name(),
                                       system.addForce(restraintff));
        lambda_lever.setRestraintForceGroup(restraints.name(), grp);

        // Update the counter for number of CustomCVForces
        n_CVForces++;
    }
}

/** Add all of the angle restraints from 'restraints' to the passed
 *  system, which is acted on by the passed LambdaLever. The number
 *  of real (non-anchor) atoms in the OpenMM::System is 'natoms'
 */
void _add_angle_restraints(const SireMM::AngleRestraints &restraints,
                           OpenMM::System &system, LambdaLever &lambda_lever,
                           int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    // energy expression of the angle restraint, which acts over three atoms
    //
    // theta = angle(P1, P2, P3)
    //
    // The energies are
    //
    // e_restraint = rho * (e_angle)
    // e_angle = ktheta(theta - theta0)^2

    const auto energy_expression = QString(
                                       "rho*k*(theta-theta0)^2;")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomAngleForce(energy_expression);

    restraintff->setName("AngleRestraintForce");
    restraintff->addPerAngleParameter("rho");
    restraintff->addPerAngleParameter("k");
    restraintff->addPerAngleParameter("theta0");

    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const double internal_to_ktheta = (1 * SireUnits::kcal_per_mol / (SireUnits::radian2)).to(SireUnits::kJ_per_mol / SireUnits::radian2);

    const auto atom_restraints = restraints.restraints();

    for (const auto &restraint : atom_restraints)
    {
        std::vector<int> particles;
        particles.resize(3);

        for (int i = 0; i < 3; ++i)
        {
            particles[i] = _to_real_atom(restraint.atoms()[i], real_atoms);
        }

        std::vector<double> parameters;
        parameters.resize(3);

        parameters[0] = 1.0;                                             // rho
        parameters[1] = restraint.ktheta().value() * internal_to_ktheta; // k
        parameters[2] = restraint.theta0().value();                      // theta0 (already in radians)

        // restraintff->addTorsion(particles, parameters);
        restraintff->addAngle(particles[0], particles[1], particles[2], parameters);
    }
}

void _add_dihedral_restraints(const SireMM::DihedralRestraints &restraints,
                              OpenMM::System &system, LambdaLever &lambda_lever,
                              int natoms, QVector<int> &real_atoms, int &force_group_counter)
{
    if (restraints.isEmpty())
        return;

    // energy expression of the dihedral restraint, which acts over four atoms
    //
    // phi = dihedral(P1, P2, P3, P4)
    //
    // The energies are
    //
    // e_restraint = rho * (e_torsion)
    // e_torsion = k_phi(dphi)^2 where
    // dphi = abs(phi - phi0)

    const auto energy_expression = QString(
                                       "rho*k*min(dtheta, two_pi-dtheta)^2;"
                                       "dtheta = abs(theta-theta0);"
                                       "two_pi=6.283185307179586;")
                                       .toStdString();

    auto *restraintff = new OpenMM::CustomTorsionForce(energy_expression);

    // it seems that OpenMM wants to call the torsion angle theta rather than phi
    // we need to rename our parameters accordingly
    restraintff->setName("TorsionRestraintForce");
    restraintff->addPerTorsionParameter("rho");
    restraintff->addPerTorsionParameter("k");
    restraintff->addPerTorsionParameter("theta0");

    restraintff->setUsesPeriodicBoundaryConditions(restraints.usesPbc());

    restraintff->setForceGroup(force_group_counter);
    lambda_lever.addRestraintIndex(restraints.name(),
                                   system.addForce(restraintff));
    lambda_lever.setRestraintForceGroup(restraints.name(), force_group_counter++);

    const double internal_to_ktheta = (1 * SireUnits::kcal_per_mol / (SireUnits::radian2)).to(SireUnits::kJ_per_mol / SireUnits::radian2);

    const auto atom_restraints = restraints.restraints();

    for (const auto &restraint : atom_restraints)
    {
        std::vector<int> particles;
        particles.resize(4);

        for (int i = 0; i < 4; ++i)
        {
            particles[i] = _to_real_atom(restraint.atoms()[i], real_atoms);
        }

        std::vector<double> parameters;
        parameters.resize(3);

        parameters[0] = 1.0;                                           // rho
        parameters[1] = restraint.kphi().value() * internal_to_ktheta; // k
        parameters[2] = restraint.phi0().value();                      // phi0 (already in radians) --> theta0

        // restraintff->addTorsion(particles, parameters);
        restraintff->addTorsion(particles[0], particles[1], particles[2], particles[3], parameters);
    }
}

/** Set explicit PME parameters if a grid or grid spacing was requested.
 *  If alpha wasn't given, it is derived from the tolerance using the
 *  same formula as OpenMM.
 */
void _set_pme_parameters(OpenMM::NonbondedForce &cljff,
                         const ForceFieldInfo &ffinfo,
                         double tolerance,
                         const std::vector<OpenMM::Vec3> &boxvecs)
{
    const auto params = ffinfo.parameters();

    double spacing = 0;

    if (params.hasProperty("pme_spacing"))
        spacing = ffinfo.getParameter("pme_spacing").to(SireUnits::Dimension::GeneralUnit(SireUnits::nanometer));

    const int grid_x = int(ffinfo.getParameter("pme_grid_x").value());

    if (grid_x <= 0 and spacing <= 0)
        return;

    double alpha = ffinfo.getParameter("pme_alpha").value();

    if (alpha <= 0)
    {
        const double cutoff = ffinfo.cutoff().to(SireUnits::nanometers);
        alpha = std::sqrt(-std::log(2.0 * tolerance)) / cutoff;
    }

    int nx, ny, nz;

    if (grid_x > 0)
    {
        nx = grid_x;
        ny = int(ffinfo.getParameter("pme_grid_y").value());
        nz = int(ffinfo.getParameter("pme_grid_z").value());
    }
    else
    {
        // use the box vector lengths so that triclinic boxes are no coarser than the requested spacing
        nx = std::max(6, int(std::ceil(std::sqrt(boxvecs[0].dot(boxvecs[0])) / spacing)));
        ny = std::max(6, int(std::ceil(std::sqrt(boxvecs[1].dot(boxvecs[1])) / spacing)));
        nz = std::max(6, int(std::ceil(std::sqrt(boxvecs[2].dot(boxvecs[2])) / spacing)));
    }

    cljff.setPMEParameters(alpha, nx, ny, nz);
}

#ifdef SIRE_USE_CUPOTENTIAL
/** Replace the "clj" NonbondedForce in 'system' with a cuPotential
 *  NvOpenMM::NonbondedForce converted from it. The new force is appended
 *  to the System and the lever's force indices are updated to match.
 */
void _convert_clj_to_cupotential(OpenMM::System &system,
                                 LambdaLever &lambda_lever)
{
    const int clj_idx = lambda_lever.getForceIndex("clj");

    if (clj_idx < 0)
        return;

    const auto *cljff = dynamic_cast<const OpenMM::NonbondedForce *>(&system.getForce(clj_idx));

    if (cljff == nullptr)
        throw SireError::invalid_cast(QObject::tr(
                                          "The 'clj' force is not an OpenMM::NonbondedForce, so it "
                                          "cannot be converted for cuPotential."),
                                      CODELOC);

    if (cljff->getNonbondedMethod() != OpenMM::NonbondedForce::PME)
        throw SireError::incompatible_error(QObject::tr(
                                                "cuPotential requires PME electrostatics in a periodic space. "
                                                "Use cutoff_type='pme', or disable 'use_cupotential'."),
                                            CODELOC);

    double alpha;
    int nx, ny, nz;
    cljff->getPMEParameters(alpha, nx, ny, nz);

    if (alpha != 0 or nx != 0 or ny != 0 or nz != 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "cuPotential chooses its own PME parameters, so explicit "
                                                "'pme_alpha', 'pme_grid' or 'pme_spacing' values (e.g. from "
                                                "PME tuning) cannot be used with 'use_cupotential'."),
                                            CODELOC);

    const double tolerance = cljff->getEwaldErrorTolerance();

    if (std::abs(tolerance - NvOpenMM::NonbondedForce::ForceErrorTolerance) > 1e-12)
        throw SireError::incompatible_error(QObject::tr(
                                                "cuPotential requires a PME tolerance of %1, but %2 was "
                                                "requested. Remove the 'tolerance' option, or set it to %1.")
                                                .arg(NvOpenMM::NonbondedForce::ForceErrorTolerance)
                                                .arg(tolerance),
                                            CODELOC);

    auto *nvff = new NvOpenMM::NonbondedForce(*cljff, NvOpenMM::NonbondedForce::AutoBoxSafety,
                                              NvOpenMM::NonbondedForce::Prolate);
    nvff->setName("CuPotentialNonbondedForce");

    system.removeForce(clj_idx);
    lambda_lever.removeForceIndex(clj_idx);
    lambda_lever.setForceIndex("clj", system.addForce(nvff));
}
#endif

/** Set the coulomb and LJ cutoff in the passed NonbondedForce,
 *  based on the information in the passed ForceFieldInfo.
 *  This sets the cutoff type (e.g. PME) and the actual
 *  cutoff length (if one is used)
 */
void _set_clj_cutoff(OpenMM::NonbondedForce &cljff,
                     const ForceFieldInfo &ffinfo,
                     const std::shared_ptr<std::vector<OpenMM::Vec3>> &boxvecs)
{
    if (ffinfo.hasCutoff())
    {
        const auto typ = ffinfo.cutoffType();

        // need to set cutoff for perturbable forcefields

        if (typ == "PME" or typ == "EWALD")
        {
            if (not ffinfo.space().isPeriodic())
            {
                throw SireError::incompatible_error(QObject::tr(
                                                        "You cannot use Ewald or PME with the non-periodic space %1.")
                                                        .arg(ffinfo.space().toString()),
                                                    CODELOC);
            }

            auto nbmethod = OpenMM::NonbondedForce::PME;

            if (typ != "PME")
                nbmethod = OpenMM::NonbondedForce::Ewald;

            cljff.setNonbondedMethod(nbmethod);

            double tolerance = ffinfo.getParameter("tolerance").value();

            if (tolerance <= 0)
                tolerance = 0.001;

            cljff.setEwaldErrorTolerance(tolerance);

            if (typ == "PME")
                _set_pme_parameters(cljff, ffinfo, tolerance, *boxvecs);
        }
        else if (typ == "REACTION_FIELD")
        {
            auto nbmethod = OpenMM::NonbondedForce::CutoffPeriodic;

            if (not ffinfo.space().isPeriodic())
            {
                nbmethod = OpenMM::NonbondedForce::CutoffNonPeriodic;
            }

            auto dielectric = ffinfo.getParameter("dielectric").value();

            if (dielectric <= 0)
                dielectric = 78.3;

            cljff.setNonbondedMethod(nbmethod);
            cljff.setReactionFieldDielectric(dielectric);
        }
        else if (typ == "CUTOFF")
        {
            // use reaction field for non-periodic spaces, and PME for periodic
            if (ffinfo.space().isPeriodic())
            {
                const auto nbmethod = OpenMM::NonbondedForce::PME;
                cljff.setNonbondedMethod(nbmethod);

                double tolerance = ffinfo.getParameter("tolerance").value();

                if (tolerance <= 0)
                    tolerance = 0.001;

                cljff.setEwaldErrorTolerance(tolerance);
            }
            else
            {
                const auto nbmethod = OpenMM::NonbondedForce::CutoffNonPeriodic;
                cljff.setNonbondedMethod(nbmethod);

                double dielectric = ffinfo.getParameter("dielectric").value();

                if (dielectric <= 0)
                    dielectric = 78.3;

                cljff.setReactionFieldDielectric(dielectric);
            }
        }

        const auto cutoff = ffinfo.cutoff().to(SireUnits::nanometers);
        cljff.setCutoffDistance(cutoff);
    }
    else
    {
        cljff.setNonbondedMethod(OpenMM::NonbondedForce::NoCutoff);
    }
}

/** Set the periodic space box vectors in the system, returning
 *  them if they are set (we don't do anything for non-periodic
 *  spaces)
 */
std::shared_ptr<std::vector<OpenMM::Vec3>>
_set_box_vectors(OpenMM::System &system,
                 const SelectorMol &mols,
                 const ForceFieldInfo &ffinfo,
                 const PropertyMap &map)
{
    // create the periodic box vectors
    std::shared_ptr<std::vector<OpenMM::Vec3>> boxvecs;

    if (ffinfo.space().isPeriodic())
    {
        boxvecs.reset(new std::vector<OpenMM::Vec3>(3));
        auto boxvecs_data = boxvecs->data();

        if (ffinfo.space().isA<SireVol::PeriodicBox>())
        {
            const auto &space = ffinfo.space().asA<SireVol::PeriodicBox>();

            const double x = space.dimensions()[0] * OpenMM::NmPerAngstrom;
            const double y = space.dimensions()[1] * OpenMM::NmPerAngstrom;
            const double z = space.dimensions()[2] * OpenMM::NmPerAngstrom;

            boxvecs_data[0] = OpenMM::Vec3(x, 0, 0);
            boxvecs_data[1] = OpenMM::Vec3(0, y, 0);
            boxvecs_data[2] = OpenMM::Vec3(0, 0, z);
        }
        else if (ffinfo.space().isA<SireVol::TriclinicBox>())
        {
            const auto &space = ffinfo.space().asA<SireVol::TriclinicBox>();

            // Get the three triclinic box vectors.
            const auto v0 = space.vector0();
            const auto v1 = space.vector1();
            const auto v2 = space.vector2();

            // Get cell matrix components in nm.
            const double xx = v0.x() * OpenMM::NmPerAngstrom;
            const double xy = v0.y() * OpenMM::NmPerAngstrom;
            const double xz = v0.z() * OpenMM::NmPerAngstrom;
            const double yx = v1.x() * OpenMM::NmPerAngstrom;
            const double yy = v1.y() * OpenMM::NmPerAngstrom;
            const double yz = v1.z() * OpenMM::NmPerAngstrom;
            const double zx = v2.x() * OpenMM::NmPerAngstrom;
            const double zy = v2.y() * OpenMM::NmPerAngstrom;
            const double zz = v2.z() * OpenMM::NmPerAngstrom;

            boxvecs_data[0] = OpenMM::Vec3(xx, xy, xz);
            boxvecs_data[1] = OpenMM::Vec3(yx, yy, yz);
            boxvecs_data[2] = OpenMM::Vec3(zx, zy, zz);
        }

        system.setDefaultPeriodicBoxVectors(boxvecs_data[0],
                                            boxvecs_data[1],
                                            boxvecs_data[2]);
    }
    else
    {
        // Set the box vectors based on the AABox of the system and nonbonded
        // cutoff distance.

        QVector<QVector<SireMaths::Vector>> all_coords;

        // Get the coordinates from all of the molecules.
        for (const auto &mol : mols)
        {
            const auto coords = mol.property(map["coordinates"]).asA<SireMol::AtomCoords>().toVector();
            all_coords.append(coords);
        }

        // Create an AABox.
        const auto aabox = SireVol::AABox(all_coords);

        // Work out the minimum box size and convert from Angstroms to nm.
        auto min_box = 2.0 * aabox.halfExtents() * 0.1;

        // Adjust the box size based on the cutoff distance.
        if (ffinfo.hasCutoff())
        {
            // Get the nonbonded cutoff.
            const auto double_cutoff = 2.0 * ffinfo.cutoff().to(SireUnits::nanometers);
            min_box += SireMaths::Vector(double_cutoff, double_cutoff, double_cutoff);
        }

        boxvecs.reset(new std::vector<OpenMM::Vec3>(3));
        auto boxvecs_data = boxvecs->data();

        boxvecs_data[0] = OpenMM::Vec3(min_box.x(), 0, 0);
        boxvecs_data[1] = OpenMM::Vec3(0, min_box.y(), 0);
        boxvecs_data[2] = OpenMM::Vec3(0, 0, min_box.z());

        system.setDefaultPeriodicBoxVectors(boxvecs_data[0],
                                            boxvecs_data[1],
                                            boxvecs_data[2]);
    }

    return boxvecs;
}

class IndexPair
{
public:
    IndexPair(int atom0 = 0, int atom1 = 0) : _atom0(atom0), _atom1(atom1)
    {
        if (atom1 < atom0)
        {
            std::swap(_atom0, _atom1);
        }
    }

    bool operator==(const IndexPair &other) const
    {
        return _atom0 == other._atom0 and _atom1 == other._atom1;
    }

    int _atom0;
    int _atom1;
};

uint qHash(const IndexPair &pair)
{
    return qHash(pair._atom0) ^ qHash(pair._atom1);
}

/**

This is the (monster) function that converts a passed set of Sire
molecules (in the passed SelectorMols) into an OpenMM::System,
controlled via the properties in the passed PropertyMap.

The OpenMM::System is constructed in the passed (empty)
OpenMM::System that is the first argument. This is because this
function is called from Python, and this was the only way found to
have the resulting OpenMM::System make its way back up to the
Python layer.

This returns an extra set of metadata that doesn't fit into the
OpenMM::System. This metadata includes information about any
perturbations, the atom index, plus the coordinates and velocities
from the molecules (if these could be found)

This is a monster function, as it does need to do everything, and
the parts of not easily decomposable (they need information from
a prior part that could be passed as function arguments, but
would be messy).

This function is best read as a sequence of stages. These stages
are commented within the function. The stages are:

1. Initialisation - copying molecular data from sire into OpenMMMolecule

2. Create base forces (forcefields)

3. Define the LambdaLever and LambdaSchedule

4. Define the forces (forcefields) for the ghost atoms

5. Copy atomistic forcefield parameters to the OpenMM forces

6. Set up the nonbonded pair exceptions

7. Set up the restraints

8. Copy across all of the coordinates and velocities

*/
OpenMMMetaData SireOpenMM::sire_to_openmm_system(OpenMM::System &system,
                                                 const SelectorMol &mols,
                                                 const PropertyMap &map)
{
    ///
    /// Stage 1 - initialisation.
    ///
    /// Aim is to copy all of the molecular information from the
    /// sire SelectorMol and put it into a set of OpenMMMolecule
    /// objects ready for that information to then be fed into the
    /// OpenMM::System.
    ///
    /// We assume that a valid, empty OpenMM::System has been
    /// passed to us
    ///

    // We get the forcefield parameters from the map (e.g. cutoffs etc)
    ForceFieldInfo ffinfo(mols, map);

    // Some initialisation - do we have anything to convert?
    const int nmols = mols.count();

    if (nmols == 0)
    {
        // nothing to do
        return OpenMMMetaData();
    }

    // set the box vectors for periodic spaces
    auto boxvecs = _set_box_vectors(system, mols, ffinfo, map);

    // Are any of the molecules perturbable, and if they are,
    // should we just ignore perturbations?
    bool ignore_perturbations = false;
    bool any_perturbable = false;

    if (map.specified("ignore_perturbations"))
    {
        ignore_perturbations = map["ignore_perturbations"].value().asABoolean();
    }

    // Extract all of the data needed by OpenMM from the Sire
    // molecules into some temporary OpenMMMolecule objects
    QVector<OpenMMMolecule> openmm_mols(nmols);
    auto openmm_mols_data = openmm_mols.data();

    // Create a vector containing the start index for the atoms in each molecule.
    QVector<int> start_atom_index(nmols);
    start_atom_index[0] = 0;
    for (int i = 1; i < nmols; ++i)
    {
        start_atom_index[i] = start_atom_index[i - 1] + mols[i - 1].nAtoms();
    }

    if (SireBase::should_run_in_parallel(nmols, map))
    {
        tbb::parallel_for(tbb::blocked_range<int>(0, mols.count()), [&](const tbb::blocked_range<int> &r)
                          {
                for (int i=r.begin(); i<r.end(); ++i)
                {
                    openmm_mols_data[i] = OpenMMMolecule(mols[i], start_atom_index[i], map);
                } });
    }
    else
    {
        for (int i = 0; i < nmols; ++i)
        {
            openmm_mols_data[i] = OpenMMMolecule(mols[i], start_atom_index[i], map);
        }
    }

    // check to see if there are any perturbable molecules
    bool any_ring_breaking = false;
    bool any_ring_making = false;

    if (not ignore_perturbations)
    {
        for (int i = 0; i < nmols; ++i)
        {
            if (openmm_mols_data[i].isPerturbable())
            {
                any_perturbable = true;
            }

            if (not openmm_mols_data[i].ring_breaking_pairs.isEmpty())
                any_ring_breaking = true;

            if (not openmm_mols_data[i].ring_making_pairs.isEmpty())
                any_ring_making = true;
        }
    }

    QSet<int> fixed_atoms;

    if (map.specified("fixed"))
    {
        // this should be a list of indexes of atoms to fix
        const auto idxs = map["fixed"].value().asA<SireBase::IntegerArrayProperty>().toVector();

        if (not idxs.isEmpty())
        {
            fixed_atoms.reserve(idxs.count());

            for (const auto &idx : idxs)
            {
                fixed_atoms.insert(idx);
            }
        }
    }

    // End of stage 1 - we have now extracted all of the molecular information
    // and have worked out what parameters to use and whether any of the
    // molecules are perturbable

    ///
    /// Stage 2 - Base Forces
    ///
    /// Aim is to create the base forces, e.g. Nonbonded, Bond, Angle,
    /// Torsion. These forces are created and parameterised via the
    /// PropertyMap and ForceFieldInfo (e.g. cutoff type etc)
    ///

    // Force for the Coulomb and LJ (CLJ) energy between
    // all non-perturbable atoms
    OpenMM::NonbondedForce *cljff = new OpenMM::NonbondedForce();

#ifdef SIRE_USE_CUSTOMVOLUMEFORCE
    bool use_dispersion_correction = false;

    if (map.specified("use_dispersion_correction"))
    {
        use_dispersion_correction = map["use_dispersion_correction"].value().asABoolean();
    }
#else
    if (map.specified("use_dispersion_correction"))
    {
        SireBase::Console::warning(QObject::tr(
            "use_dispersion_correction is not supported because this version of "
            "Sire was built against OpenMM < 8.3, which lacks CustomVolumeForce. "
            "The option will be ignored."));
    }
#endif

    bool is_gcmc = false;
    int num_gcmc_waters = 0;

    if (map.specified("use_gcmc_lrc"))
    {
        is_gcmc = map["use_gcmc_lrc"].value().asABoolean();
    }
    if (is_gcmc && map.specified("num_gcmc_waters"))
    {
        num_gcmc_waters = map["num_gcmc_waters"].value().asAnInteger();
    }

    // LRC for the NonbondedForce is handled analytically via a CustomVolumeForce
    // (background-lrc) updated each lambda step, so we always disable it here.
    cljff->setUseDispersionCorrection(false);

    // set the non-bonded cutoff type and length based on
    // the infomation in ffinfo
    _set_clj_cutoff(*cljff, ffinfo, boxvecs);

    // now create the base bond, angle, torsion and CMAP forcefields
    OpenMM::HarmonicBondForce *bondff = new OpenMM::HarmonicBondForce();
    OpenMM::HarmonicAngleForce *angff = new OpenMM::HarmonicAngleForce();
    OpenMM::PeriodicTorsionForce *dihff = new OpenMM::PeriodicTorsionForce();
    OpenMM::CMAPTorsionForce *cmapff = new OpenMM::CMAPTorsionForce();

    // now create the engine for computing QM forces on atoms
    QMForce *qmff = 0;

    if (map.specified("qm_engine"))
    {
        try
        {
            auto &engine = map["qm_engine"].value().asA<QMEngine>();
            qmff = engine.createForce();
            qmff->setName("QMForce");
        }
        catch (...)
        {
            throw SireError::incompatible_error(QObject::tr("Invalid QM engine!"), CODELOC);
        }

        // The QM engine indexes atoms and charges by OpenMM particle, which extra
        // virtual site particles would shift.
        for (const auto &mol : openmm_mols)
        {
            if (mol.has_vs)
                throw SireError::unsupported(QObject::tr(
                                                 "QM/MM simulations don't support molecules with virtual sites "
                                                 "that are added as extra particles."),
                                             CODELOC);
        }

        const auto nbmethod = cljff->getNonbondedMethod();

        if (nbmethod == OpenMM::NonbondedForce::CutoffPeriodic or
            nbmethod == OpenMM::NonbondedForce::CutoffNonPeriodic)
        {
            qmff->setReactionField(cljff->getCutoffDistance(),
                                   cljff->getReactionFieldDielectric());
        }
    }

    // end of stage 2 - we now have the base forces

    ///
    /// Stage 3 - define the LambdaLever and LambdaSchedule
    ///
    /// Aim is to create the lambda lever that perturbs forcefield
    /// potentials from the reference state to the perturbed state.
    /// This lever exists even if there are no perturbable molecules,
    /// as it provides useful metadata about the OpenMM::System.
    ///

    // First, create the LambdaLever
    LambdaLever lambda_lever;

    // Let the user supply their own schedule for any perturbations
    if (map.specified("schedule"))
    {
        lambda_lever.setSchedule(
            map["schedule"].value().asA<LambdaSchedule>());
    }
    else if (any_perturbable)
    {
        // use a standard morph if we have an alchemical or QM perturbation
        lambda_lever.setSchedule(
            LambdaSchedule::standard_morph());
    }

    // Each named force is placed into its own force group so that energies
    // can be queried and cached per-group. The counter starts at 0 and
    // increments for each named force added to the system.
    int force_group_counter = 0;

    // Add any QM force first so that we can guarantee that it is index zero.
    if (qmff != 0)
    {
        qmff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("qmff", system.addForce(qmff));
        lambda_lever.setForceGroup("qmff", force_group_counter++);
        lambda_lever.addLever("qm_scale");
    }

    // We can now add the standard forces to the OpenMM::System.
    // We do this here, so that we can capture the index of the
    // force and associate it with a name in the lever.
    cljff->setForceGroup(force_group_counter);
    lambda_lever.setForceIndex("clj", system.addForce(cljff));
    lambda_lever.setForceGroup("clj", force_group_counter++);

    // We also want to name the levers available for this force,
    // e.g. we can change the charge, sigma and epsilon parameters
    lambda_lever.addLever("charge");
    lambda_lever.addLever("sigma");
    lambda_lever.addLever("epsilon");

    // and the exceptions
    lambda_lever.addLever("charge_scale");
    lambda_lever.addLever("lj_scale");

    // Do the same for the bond, angle and torsion forces
    bondff->setForceGroup(force_group_counter);
    lambda_lever.setForceIndex("bond", system.addForce(bondff));
    lambda_lever.setForceGroup("bond", force_group_counter++);
    lambda_lever.addLever("bond_length");
    lambda_lever.addLever("bond_k");

    angff->setForceGroup(force_group_counter);
    lambda_lever.setForceIndex("angle", system.addForce(angff));
    lambda_lever.setForceGroup("angle", force_group_counter++);
    lambda_lever.addLever("angle_size");
    lambda_lever.addLever("angle_k");

    dihff->setForceGroup(force_group_counter);
    lambda_lever.setForceIndex("torsion", system.addForce(dihff));
    lambda_lever.setForceGroup("torsion", force_group_counter++);
    lambda_lever.addLever("torsion_phase");
    lambda_lever.addLever("torsion_k");

    ///
    /// Stage 4 - define the forces for ghost atoms
    ///
    /// We now need to create the forces that enable the use of a
    /// softening potential that smooths the interactions of
    /// any ghost atoms that are created or deleted. We skip
    /// this bit if there are no ghost atoms
    ///

    OpenMM::CustomBondForce *ghost_14ff = 0;
    OpenMM::CustomBondForce *ghost_pairff = 0;
    OpenMM::CustomBondForce *ghost_pair_rff = 0;
    OpenMM::CustomBondForce *ring_breaking_rff = 0;
    OpenMM::CustomBondForce *ring_making_rff = 0;
    OpenMM::CustomBondForce *exception_rff = 0;
    OpenMM::CustomBondForce *ring_breaking_ff = 0;
    OpenMM::CustomBondForce *ring_making_ff = 0;
    OpenMM::CustomNonbondedForce *ghost_ghostff = 0;
    OpenMM::CustomNonbondedForce *ghost_nonghostff = 0;

    if (any_perturbable)
    {
        lambda_lever.addLever("alpha");
        lambda_lever.addLever("kappa");

        // somd uses a default shift_delta of 2.0 A
        SireUnits::Dimension::Length shift_delta = 2.0 * SireUnits::angstrom;

        if (map.specified("shift_delta"))
        {
            const auto &value = map["shift_delta"].value();

            if (value.isA<SireBase::LengthProperty>())
                shift_delta = value.asA<SireBase::LengthProperty>().value();
            else
                shift_delta = value.asA<SireBase::GeneralUnitProperty>().toUnit<SireUnits::Dimension::Length>();
        }

        if (shift_delta.value() < 0)
            shift_delta = 0.0 * SireUnits::angstrom;

        // somd uses a default shift_coulomb of 1 A
        double shift_coulomb = SireMaths::pow_2((1 * SireUnits::angstrom).to(SireUnits::nanometer));

        if (map.specified("shift_coulomb"))
        {
            const auto &value = map["shift_coulomb"].value();

            if (value.isA<SireBase::LengthProperty>())
                shift_coulomb = SireMaths::pow_2(value.asA<SireBase::LengthProperty>().value().to(SireUnits::nanometer));
            else
                shift_coulomb = SireMaths::pow_2(
                    value.asA<SireBase::GeneralUnitProperty>().toUnit<SireUnits::Dimension::Length>().to(SireUnits::nanometer));
        }

        // use a Taylor LJ power of 1
        int taylor_power = 1;

        if (map.specified("taylor_power"))
        {
            taylor_power = map["taylor_power"].value().asAnInteger();
        }

        if (taylor_power < 0)
            taylor_power = 0;
        else if (taylor_power > 4)
            taylor_power = 4;

        // by default we use zacharias softening
        bool use_taylor_softening = false;

        if (map.specified("use_taylor_softening"))
        {
            use_taylor_softening = map["use_taylor_softening"].value().asABoolean();
        }

        if (map.specified("use_zacharias_softening"))
        {
            use_taylor_softening = not map["use_zacharias_softening"].value().asABoolean();
        }

        // use_beutler_softening overrides taylor/zacharias if set
        bool use_beutler_softening = false;

        if (map.specified("use_beutler_softening"))
        {
            use_beutler_softening = map["use_beutler_softening"].value().asABoolean();
        }

        double beutler_alpha = 0.5;

        if (map.specified("beutler_alpha"))
        {
            beutler_alpha = map["beutler_alpha"].value().asADouble();
        }

        if (beutler_alpha < 0.0)
            beutler_alpha = 0.0;

        auto taylor_power_expression = [](const QString &alpha, int power)
        {
            if (power == 0)
                return QString("1");
            else if (power == 1)
                return QString("%1").arg(alpha);
            else if (power == 2)
                return QString("%1*%1").arg(alpha);
            else
                return QString("%1^%2").arg(alpha).arg(power);
        };

        // see below for the description of this energy expression
        std::string nb14_expression, clj_expression;

        if (use_beutler_softening)
        {
            // Beutler et al., Chem. Phys. Lett., 1994
            //   V_{LJ}(r) = (1-alpha) * 4 epsilon [
            //                 sigma^12 / (beutler_alpha*sigma^6*alpha + r^6)^2
            //               - sigma^6  / (beutler_alpha*sigma^6*alpha + r^6) ]
            //   V_{coul}(r) = q_i q_j / 4 pi eps_0 sqrt(delta + r^2)
            //   delta = shift_coulomb^2 * alpha
            nb14_expression = QString(
                                  "coul_nrg+lj_nrg;"
                                  "coul_nrg=138.9354558466661*q*((1/sqrt((%1*alpha)+r_safe^2))-(kappa/r_safe));"
                                  "lj_nrg=(1-alpha)*four_epsilon*sig6*(sig6-1);"
                                  "sig6=(sigma^6)/(%2*sigma^6*alpha + r_safe^6);"
                                  "r_safe=max(r, 0.001);")
                                  .arg(shift_coulomb)
                                  .arg(beutler_alpha)
                                  .toStdString();
        }
        else if (use_taylor_softening)
        {
            nb14_expression = QString(
                                  "coul_nrg+lj_nrg;"
                                  "coul_nrg=138.9354558466661*q*((1/sqrt((%1*alpha)+r_safe^2))-(kappa/r_safe));"
                                  "lj_nrg=four_epsilon*sig6*(sig6-1);"
                                  "sig6=(sigma^6)/(%2*sigma^6 + r_safe^6);"
                                  "r_safe=max(r, 0.001);")
                                  .arg(shift_coulomb)
                                  .arg(taylor_power_expression("alpha", taylor_power))
                                  .toStdString();
        }
        else
        {
            nb14_expression = QString(
                                  "coul_nrg+lj_nrg;"
                                  "coul_nrg=138.9354558466661*q*((1/sqrt((%1*alpha)+r_safe^2))-(kappa/r_safe));"
                                  "lj_nrg=four_epsilon*sig6*(sig6-1);"
                                  "sig6=(sigma^6)/(((sigma*delta) + r_safe^2)^3);"
                                  "r_safe=max(r, 0.001);"
                                  "delta=%2*alpha;")
                                  .arg(shift_coulomb)
                                  .arg(shift_delta.to(SireUnits::nanometer))
                                  .toStdString();
        }

        // Ring-breaking/making softcore expressions: same functional form as
        // ghost-14 but using global parameters so a single alpha/kappa value
        // is shared across all bonds in each force and can be driven by the
        // schedule without per-bond tracking infrastructure.
        std::string rb_expression, rm_expression;
        const bool need_rb = any_ring_breaking or any_ring_making;

        // The ring-break/make CustomBondForce provides only the softcore LJ.
        // Coulomb is handled separately: the CLJ exception in NonbondedForce
        // carries coul_kappa*q_a0*q_a1, where coul_kappa is a dedicated schedule
        // lever that is zero during potential_swap/restraints_off/ring_open and
        // ramps 0→1 only during the morph stage (where atoms are already separated
        // by the LJ softcore). Decoupling the Coulomb onset from the LJ onset
        // avoids spurious attraction when the ring-break pair has opposite partial
        // charges and the softcore LJ repulsion is still weak.
        if (need_rb and use_beutler_softening)
        {
            rb_expression = QString(
                                "lj_nrg;"
                                "lj_nrg=(1-ring_break_alpha)*four_epsilon*sig6*(sig6-1);"
                                "sig6=(sigma^6)/(%1*sigma^6*ring_break_alpha + r_safe^6);"
                                "r_safe=max(r, 0.001);")
                                .arg(beutler_alpha)
                                .toStdString();
            rm_expression = QString(
                                "lj_nrg;"
                                "lj_nrg=(1-ring_make_alpha)*four_epsilon*sig6*(sig6-1);"
                                "sig6=(sigma^6)/(%1*sigma^6*ring_make_alpha + r_safe^6);"
                                "r_safe=max(r, 0.001);")
                                .arg(beutler_alpha)
                                .toStdString();
        }
        else if (use_taylor_softening)
        {
            rb_expression = QString(
                                "lj_nrg;"
                                "lj_nrg=(1-ring_break_alpha)*four_epsilon*sig6*(sig6-1);"
                                "sig6=(sigma^6)/(%1*sigma^6 + r_safe^6);"
                                "r_safe=max(r, 0.001);")
                                .arg(taylor_power_expression("ring_break_alpha", taylor_power))
                                .toStdString();
            rm_expression = QString(
                                "lj_nrg;"
                                "lj_nrg=(1-ring_make_alpha)*four_epsilon*sig6*(sig6-1);"
                                "sig6=(sigma^6)/(%1*sigma^6 + r_safe^6);"
                                "r_safe=max(r, 0.001);")
                                .arg(taylor_power_expression("ring_make_alpha", taylor_power))
                                .toStdString();
        }
        else
        {
            rb_expression = QString(
                                "lj_nrg;"
                                "lj_nrg=(1-ring_break_alpha)*four_epsilon*sig6*(sig6-1);"
                                "sig6=(sigma^6)/(((sigma*delta)+r_safe^2)^3);"
                                "r_safe=max(r, 0.001);"
                                "delta=%1*ring_break_alpha;")
                                .arg(shift_delta.to(SireUnits::nanometer))
                                .toStdString();
            rm_expression = QString(
                                "lj_nrg;"
                                "lj_nrg=(1-ring_make_alpha)*four_epsilon*sig6*(sig6-1);"
                                "sig6=(sigma^6)/(((sigma*delta)+r_safe^2)^3);"
                                "r_safe=max(r, 0.001);"
                                "delta=%1*ring_make_alpha;")
                                .arg(shift_delta.to(SireUnits::nanometer))
                                .toStdString();
        }

        // ring_break_alpha=1 initially: fully soft at the bonded (ring-closed)
        // end state so the pair interaction grows from zero as lambda moves into
        // the morph stage. Coulomb is handled by the CLJ exception (coul_kappa
        // lever), not per-bond parameters — only sigma and four_epsilon are needed.
        if (any_ring_breaking)
        {
            ring_breaking_ff = new OpenMM::CustomBondForce(rb_expression);
            ring_breaking_ff->setName("RingBreakingBondForce");
            ring_breaking_ff->addGlobalParameter("ring_break_alpha", 1.0);
            ring_breaking_ff->addPerBondParameter("sigma");
            ring_breaking_ff->addPerBondParameter("four_epsilon");
            ring_breaking_ff->setUsesPeriodicBoundaryConditions(false);
        }

        // ring_make_alpha=0 initially: hard at the nonbonded (ring-open) end
        // so the pair interacts normally there. Coulomb via CLJ exception only.
        if (any_ring_making)
        {
            ring_making_ff = new OpenMM::CustomBondForce(rm_expression);
            ring_making_ff->setName("RingMakingBondForce");
            ring_making_ff->addGlobalParameter("ring_make_alpha", 0.0);
            ring_making_ff->addPerBondParameter("sigma");
            ring_making_ff->addPerBondParameter("four_epsilon");
            ring_making_ff->setUsesPeriodicBoundaryConditions(false);
        }

        ghost_14ff = new OpenMM::CustomBondForce(nb14_expression);
        ghost_14ff->setName("Ghost14BondForce");

        ghost_14ff->addPerBondParameter("q");
        ghost_14ff->addPerBondParameter("sigma");
        ghost_14ff->addPerBondParameter("four_epsilon");
        ghost_14ff->addPerBondParameter("alpha");
        ghost_14ff->addPerBondParameter("kappa");

        // short-range intramolecular term that should not use
        // periodic boundaries or cutoffs
        ghost_14ff->setUsesPeriodicBoundaryConditions(false);

        // intramolecular ghost/ghost pairs, which have the same form as the
        // ghost/ghost interaction, but with the Coulomb term not cut off
        auto ghost_pair_expression = nb14_expression;

        if (cljff->getNonbondedMethod() != OpenMM::NonbondedForce::NoCutoff)
        {
            const auto lj_start = ghost_pair_expression.find(';');

            ghost_pair_expression = QString("coul_nrg+step(%1-r)*lj_nrg;")
                                        .arg(cljff->getCutoffDistance(), 0, 'g', 17)
                                        .toStdString() +
                                    ghost_pair_expression.substr(lj_start + 1);
        }

        ghost_pairff = new OpenMM::CustomBondForce(ghost_pair_expression);
        ghost_pairff->setName("GhostGhostBondForce");

        ghost_pairff->addPerBondParameter("q");
        ghost_pairff->addPerBondParameter("sigma");
        ghost_pairff->addPerBondParameter("four_epsilon");
        ghost_pairff->addPerBondParameter("alpha");
        ghost_pairff->addPerBondParameter("kappa");

        ghost_pairff->setUsesPeriodicBoundaryConditions(false);

        // the hard Coulomb for intramolecular ghost/ghost and ring-breaking/making
        // pairs is a NonbondedForce exception, which has no reaction field, so
        // add the difference from a normal pair
        const auto nbmethod = cljff->getNonbondedMethod();

        if (nbmethod == OpenMM::NonbondedForce::CutoffPeriodic or
            nbmethod == OpenMM::NonbondedForce::CutoffNonPeriodic)
        {
            const double rc = cljff->getCutoffDistance();
            const double eps = cljff->getReactionFieldDielectric();
            const double krf = (eps - 1.0) / ((2.0 * eps + 1.0) * rc * rc * rc);
            const double crf = (3.0 * eps) / ((2.0 * eps + 1.0) * rc);

            const auto rf_expression =
                QString("138.9354558466661*q*select(step(r-%1), -1/r, %2*r^2-%3)")
                    .arg(rc, 0, 'g', 17)
                    .arg(krf, 0, 'g', 17)
                    .arg(crf, 0, 'g', 17)
                    .toStdString();

            auto create_rf_force = [&](const char *name)
            {
                auto ff = new OpenMM::CustomBondForce(rf_expression);
                ff->setName(name);
                ff->addPerBondParameter("q");
                ff->setUsesPeriodicBoundaryConditions(false);
                return ff;
            };

            ghost_pair_rff = create_rf_force("GhostGhostReactionFieldForce");

            // exceptions that are normal pairs in an end state, e.g. pairs
            // across a bond that is broken by a ring-breaking perturbation
            exception_rff = create_rf_force("ExceptionReactionFieldForce");

            if (ring_breaking_ff != 0)
                ring_breaking_rff = create_rf_force("RingBreakingReactionFieldForce");

            if (ring_making_ff != 0)
                ring_making_rff = create_rf_force("RingMakingReactionFieldForce");
        }

        if (use_beutler_softening)
        {
            // Beutler et al., Chem. Phys. Lett., 1994
            //
            //   V_{LJ}(r) = (1-alpha) * 4 epsilon [
            //                 sigma^12 / (beutler_alpha*sigma^6*alpha + r^6)^2
            //               - sigma^6  / (beutler_alpha*sigma^6*alpha + r^6) ]
            //
            // half_sigma and two_sqrt_epsilon are supplied to save cycles.
            //
            clj_expression = QString("coul_nrg+lj_nrg;"
                                     "coul_nrg=138.9354558466661*q1*q2*((1/sqrt((%1*max_alpha)+r_safe^2))-(max_kappa/r_safe));"
                                     "lj_nrg=(1-max_alpha)*two_sqrt_epsilon1*two_sqrt_epsilon2*sig6*(sig6-1);"
                                     "sig6=(sigma^6)/(%2*sigma^6*max_alpha + r_safe^6);"
                                     "r_safe=max(r, 0.001);"
                                     "max_kappa=max(kappa1, kappa2);"
                                     "max_alpha=max(alpha1, alpha2);"
                                     "sigma=half_sigma1+half_sigma2;")
                                 .arg(shift_coulomb)
                                 .arg(beutler_alpha)
                                 .toStdString();
        }
        else if (use_taylor_softening)
        {
            // this uses the following potentials
            //            Zacharias and McCammon, J. Chem. Phys., 1994, and also,
            //            Michel et al., JCTC, 2007
            //            LJ is Rich Taylor's softcore LJ
            //
            //   V_{LJ}(r) = 4 epsilon [ (sigma^12 / (alpha^m sigma^6 + r^6)^2) -
            //                           (sigma^6  / (alpha^m sigma^6 + r^6) ) ]
            //
            //   V_{coul}(r) = q_i q_j / 4 pi eps_0 (delta+r^2)^(1/2)
            //
            //   delta = shift_coulomb^2 * alpha
            //
            // Note that we supply half_sigma and two_sqrt_epsilon to save some
            // cycles
            //
            // Note also that we subtract the normal coulomb energy as this
            // is calculated during the standard NonbondedForce
            //
            // 138.9354558466661 is the constant needed to get energies in
            // kJ mol-1 given the units of charge (|e|) and distance (nm)
            //
            clj_expression = QString("coul_nrg+lj_nrg;"
                                     "coul_nrg=138.9354558466661*q1*q2*((1/sqrt((%1*max_alpha)+r_safe^2))-(max_kappa/r_safe));"
                                     "lj_nrg=two_sqrt_epsilon1*two_sqrt_epsilon2*sig6*(sig6-1);"
                                     "sig6=(sigma^6)/(%2*sigma^6 + r_safe^6);"
                                     "r_safe=max(r, 0.001);"
                                     "max_kappa=max(kappa1, kappa2);"
                                     "max_alpha=max(alpha1, alpha2);"
                                     "sigma=half_sigma1+half_sigma2;")
                                 .arg(shift_coulomb)
                                 .arg(taylor_power_expression("max_alpha", taylor_power))
                                 .toStdString();
        }
        else
        {
            // this uses the following potentials
            //            Zacharias and McCammon, J. Chem. Phys., 1994, and also,
            //            Michel et al., JCTC, 2007
            //
            //   V_{LJ}(r) = 4 epsilon [ ( sigma^12 / (delta*sigma + r^2)^6 ) -
            //                           ( sigma^6  / (delta*sigma + r^2)^3 ) ]
            //
            //   delta = shift_delta * alpha
            //
            //   V_{coul}(r) = q_i q_j / 4 pi eps_0 (delta+r^2)^(1/2)
            //
            //   delta = shift_coulomb^2 * alpha
            //
            // Note that we pre-calculate delta as a forcefield parameter,
            // and also supply half_sigma and two_sqrt_epsilon to save some
            // cycles
            //
            // Note also that we subtract the normal coulomb energy as this
            // is calculated during the standard NonbondedForce
            //
            // 138.9354558466661 is the constant needed to get energies in
            // kJ mol-1 given the units of charge (|e|) and distance (nm)
            //
            clj_expression = QString("coul_nrg+lj_nrg;"
                                     "coul_nrg=138.9354558466661*q1*q2*((1/sqrt((%1*max_alpha)+r_safe^2))-(max_kappa/r_safe));"
                                     "lj_nrg=two_sqrt_epsilon1*two_sqrt_epsilon2*sig6*(sig6-1);"
                                     "sig6=(sigma^6)/(((sigma*delta) + r_safe^2)^3);"
                                     "delta=%2*max_alpha;"
                                     "r_safe=max(r, 0.001);"
                                     "max_kappa=max(kappa1, kappa2);"
                                     "max_alpha=max(alpha1, alpha2);"
                                     "sigma=half_sigma1+half_sigma2;")
                                 .arg(shift_coulomb)
                                 .arg(shift_delta.to(SireUnits::nanometer))
                                 .toStdString();
        }

        ghost_ghostff = new OpenMM::CustomNonbondedForce(clj_expression);
        ghost_ghostff->setName("GhostGhostNonbondedForce");
        ghost_nonghostff = new OpenMM::CustomNonbondedForce(clj_expression);
        ghost_nonghostff->setName("GhostNonGhostNonbondedForce");

        ghost_ghostff->addPerParticleParameter("q");
        ghost_ghostff->addPerParticleParameter("half_sigma");
        ghost_ghostff->addPerParticleParameter("two_sqrt_epsilon");
        ghost_ghostff->addPerParticleParameter("alpha");
        ghost_ghostff->addPerParticleParameter("kappa");

        ghost_nonghostff->addPerParticleParameter("q");
        ghost_nonghostff->addPerParticleParameter("half_sigma");
        ghost_nonghostff->addPerParticleParameter("two_sqrt_epsilon");
        ghost_nonghostff->addPerParticleParameter("alpha");
        ghost_nonghostff->addPerParticleParameter("kappa");

        // LRC for the ghost soft-core is handled analytically via a CustomVolumeForce
        // (Coulomb has no well-defined LRC; LJ tail is handled by the ghost-lrc force).
        ghost_ghostff->setUseLongRangeCorrection(false);
        ghost_nonghostff->setUseLongRangeCorrection(false);

        if (ffinfo.hasCutoff())
        {
            if (ffinfo.space().isPeriodic())
            {
                ghost_ghostff->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffPeriodic);
                ghost_nonghostff->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffPeriodic);
            }
            else
            {
                ghost_ghostff->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffNonPeriodic);
                ghost_nonghostff->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffNonPeriodic);
            }

            ghost_ghostff->setCutoffDistance(ffinfo.cutoff().to(SireUnits::nanometers));
            ghost_nonghostff->setCutoffDistance(ffinfo.cutoff().to(SireUnits::nanometers));
        }
        else
        {
            ghost_ghostff->setNonbondedMethod(OpenMM::CustomNonbondedForce::NoCutoff);
            ghost_nonghostff->setNonbondedMethod(OpenMM::CustomNonbondedForce::NoCutoff);
        }

        ghost_ghostff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("ghost/ghost", system.addForce(ghost_ghostff));
        lambda_lever.setForceGroup("ghost/ghost", force_group_counter);

        // the intramolecular pairs are part of the ghost/ghost interaction
        ghost_pairff->setForceGroup(force_group_counter++);
        lambda_lever.setDependentForceIndex("ghost/ghost-pairs", system.addForce(ghost_pairff));

        // the reaction field correction is part of the hard Coulomb
        if (ghost_pair_rff != 0)
        {
            ghost_pair_rff->setForceGroup(lambda_lever.getForceGroup("clj"));
            lambda_lever.setDependentForceIndex("clj-ghost-pairs", system.addForce(ghost_pair_rff));
        }

        ghost_nonghostff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("ghost/non-ghost", system.addForce(ghost_nonghostff));
        lambda_lever.setForceGroup("ghost/non-ghost", force_group_counter++);

#ifdef SIRE_USE_CUSTOMVOLUMEFORCE
        // Analytic LJ LRC: E = lrc_coeff / V, updated each lambda step via
        // a cached closed-form sum over interaction-group pairs.
        if (use_dispersion_correction && ffinfo.hasCutoff() && ffinfo.space().isPeriodic())
        {
            auto ghost_lrc_ff = new OpenMM::CustomVolumeForce("lrc_coeff*lrc_scale/v");
            ghost_lrc_ff->addGlobalParameter("lrc_coeff", 0.0);
            ghost_lrc_ff->addGlobalParameter("lrc_scale", 1.0);
            ghost_lrc_ff->setName("GhostLRCForce");
            ghost_lrc_ff->setForceGroup(force_group_counter);
            lambda_lever.setForceIndex("ghost-lrc", system.addForce(ghost_lrc_ff));
            lambda_lever.setForceGroup("ghost-lrc", force_group_counter++);
        }
#endif // SIRE_USE_CUSTOMVOLUMEFORCE

        ghost_14ff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("ghost-14", system.addForce(ghost_14ff));
        lambda_lever.setForceGroup("ghost-14", force_group_counter++);

        if (ring_breaking_ff != 0)
        {
            ring_breaking_ff->setForceGroup(force_group_counter);
            lambda_lever.setForceIndex("ring-break", system.addForce(ring_breaking_ff));
            lambda_lever.setForceGroup("ring-break", force_group_counter++);
        }

        if (ring_making_ff != 0)
        {
            ring_making_ff->setForceGroup(force_group_counter);
            lambda_lever.setForceIndex("ring-make", system.addForce(ring_making_ff));
            lambda_lever.setForceGroup("ring-make", force_group_counter++);
        }

        if (exception_rff != 0)
        {
            exception_rff->setForceGroup(lambda_lever.getForceGroup("clj"));
            lambda_lever.setDependentForceIndex("clj-exceptions", system.addForce(exception_rff));
        }

        if (ring_breaking_rff != 0)
        {
            ring_breaking_rff->setForceGroup(lambda_lever.getForceGroup("clj"));
            lambda_lever.setDependentForceIndex("clj-ring-break", system.addForce(ring_breaking_rff));
        }

        if (ring_making_rff != 0)
        {
            ring_making_rff->setForceGroup(lambda_lever.getForceGroup("clj"));
            lambda_lever.setDependentForceIndex("clj-ring-make", system.addForce(ring_making_rff));
        }
    }

#ifdef SIRE_USE_CUSTOMVOLUMEFORCE
    // Analytic LRC for the NonbondedForce (all non-ghost atoms): E = lrc_background / V,
    // updated each lambda step via a cached closed-form class-pair sum.
    if (use_dispersion_correction && ffinfo.hasCutoff() && ffinfo.space().isPeriodic())
    {
        auto background_lrc_ff = new OpenMM::CustomVolumeForce("lrc_background/v");
        background_lrc_ff->addGlobalParameter("lrc_background", 0.0);
        background_lrc_ff->setName("BackgroundLRCForce");
        background_lrc_ff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("background-lrc", system.addForce(background_lrc_ff));
        lambda_lever.setForceGroup("background-lrc", force_group_counter++);
    }

    // GCMC water LRC: E = (n_w * lrc_w_solute + n_w*(n_w-1) * lrc_ww_half) / V.
    // lrc_w_solute and lrc_ww_half are pre-computed at setup; n_w is updated by
    // the GCMC sampler at each insertion/deletion move.
    if (is_gcmc && use_dispersion_correction && ffinfo.hasCutoff() && ffinfo.space().isPeriodic())
    {
        auto gcmc_lrc_ff = new OpenMM::CustomVolumeForce(
            "(n_w * lrc_w_solute + n_w * (n_w - 1) * lrc_ww_half) / v");
        gcmc_lrc_ff->addGlobalParameter("n_w", 0.0);
        gcmc_lrc_ff->addGlobalParameter("lrc_w_solute", 0.0);
        gcmc_lrc_ff->addGlobalParameter("lrc_ww_half", 0.0);
        gcmc_lrc_ff->setName("GCMCLRCForce");
        gcmc_lrc_ff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("gcmc-lrc", system.addForce(gcmc_lrc_ff));
        lambda_lever.setForceGroup("gcmc-lrc", force_group_counter++);
    }
#endif // SIRE_USE_CUSTOMVOLUMEFORCE

    // Stage 4 is complete. We now have all(*) of the forces we need to run
    // a perturbable simulation. (*) well, we will define the restraint
    // forces in a much later stage after the particles have been added.

    ///
    /// Stage 5 - Copy in the atomic forcefield parameters
    ///
    /// We now go through and copy the atomic forcefield parameters from
    /// the data in the temporary OpenMMMolecule objects into the
    /// OpenMM forces that we've just created.
    ///

    // start_index keeps track of the index of the first atom in each molecule
    int start_index = 0;

    // this is the list of atoms added, in atom order
    QList<SireMol::Selector<SireMol::Atom>> order_of_added_atoms;

    // get the 1-4 scaling factors from the first molecule
    const double coul_14_scl = openmm_mols_data[0].ffinfo.electrostatic14ScaleFactor();
    const double lj_14_scl = openmm_mols_data[0].ffinfo.vdw14ScaleFactor();

    // this maps from molecule index to the start_index for the first
    // particle in that molecule
    QVector<int> start_indexes(nmols);

    // the index to the perturbable or QM molecule for the specified molecule
    // (i.e. the 5th perturbable molecule is the 10th molecule in the System)
    QHash<int, int> idx_to_pert_idx;
    QHash<int, int> idx_to_qm_idx;

    // just a holder for all of the custom parameters for the
    // ghost forces (prevents us having to continually re-allocate it)
    std::vector<double> custom_params = {0.0, 0.0, 0.0, 0.0, 0.0};

    // the sets of particle indexes for the ghost atoms and non-ghost atoms
    QVector<int> ghost_atoms;
    QVector<int> non_ghost_atoms;

    // indices for real atoms (i.e. not virtual sites)
    // required so that restraints are applied to the correct particles
    QVector<int> real_atoms;

    // count the number of atoms and ghost atoms
    int n_atoms = 0;
    int n_ghost_atoms = 0;
    int n_vs = 0;

    for (int i = 0; i < nmols; ++i)
    {
        const auto &mol = openmm_mols_data[i];
        n_atoms += mol.nAtoms();
        n_ghost_atoms += mol.nGhostAtoms();
        if (mol.has_vs)
        {
            n_vs += mol.n_vs;
        }
    }

    // there's probably lots of optimisations we can make if the
    // number of ghost atoms is zero...
    // Making sure there is space in all arrays for virtual sites to be ghosts
    ghost_atoms.reserve(n_ghost_atoms + n_vs);
    non_ghost_atoms.reserve(n_atoms - n_ghost_atoms + n_vs);

    // the set of all ghost atoms, with the value
    // indicating if this is a from-ghost (true) or
    // a to-ghost (false)
    QVector<int> from_ghost_idxs;
    QVector<int> to_ghost_idxs;
    from_ghost_idxs.reserve(n_ghost_atoms + n_vs);
    to_ghost_idxs.reserve(n_ghost_atoms + n_vs);

    // map from CMAPParameter to OpenMM map index for non-perturbable molecules
    // (enables sharing identical grids across molecules)
    QHash<SireMM::CMAPParameter, int> shared_cmap_map_indices;

    const double cmap_k_to_openmm = (SireUnits::kcal_per_mol).to(SireUnits::kJ_per_mol);

    // loop over every molecule and add them one by one
    for (int i = 0; i < nmols; ++i)
    {
        // save the index in the OpenMM system of the first
        // particle for the first atom in this molecule
        start_indexes[i] = start_index;
        const auto &mol = openmm_mols_data[i];

        order_of_added_atoms.append(mol.atoms);

        // double-check that the molecule has a compatible forcefield with
        // the other molecules in this system
        if (std::abs(mol.ffinfo.electrostatic14ScaleFactor() - coul_14_scl) > 0.001 or
            std::abs(mol.ffinfo.vdw14ScaleFactor() - lj_14_scl) > 0.001)
        {
            throw SireError::incompatible_error(QObject::tr(
                                                    "We cannot create the OpenMM system because the forcefields "
                                                    "of %1 and %2 (%3 and %4) are not compatible. They have "
                                                    "different 1-4 non-bonded scale factors.")
                                                    .arg(mols[0].toString())
                                                    .arg(mols[i].toString())
                                                    .arg(openmm_mols_data[0].ffinfo.toString())
                                                    .arg(mol.ffinfo.toString()),
                                                CODELOC);
        }

        // is this a perturbable molecule (and we haven't disabled perturbations)?
        if (any_perturbable and mol.isPerturbable())
        {
            // this hash holds the start indicies for the various
            // parameters for this molecule (e.g. bond, angle, CLJ parameters)
            QHash<QString, qint32> start_indicies;

            // add a perturbable molecule, recording the start index
            // for each of the forcefields
            start_indicies.reserve(7);

            start_indicies.insert("clj", start_index);
            start_indicies.insert("ghost/ghost", start_index);
            start_indicies.insert("ghost/non-ghost", start_index);

            // the start index for this molecules first bond, angle or
            // torsion parameters will be however many of these
            // parameters exist already (parameters are added
            // contiguously for each molecule)
            start_indicies.insert("bond", bondff->getNumBonds());
            start_indicies.insert("angle", angff->getNumAngles());
            start_indicies.insert("torsion", dihff->getNumTorsions());

            // Only record a CMAP start index if this molecule actually has
            // CMAP torsions.  If we always insert here, start_index is never
            // -1 in the lambda lever, and updateParametersInContext is called
            // on an uninitialised GPU force for molecules with no CMAP terms.
            if (not mol.cmap_params.isEmpty())
                start_indicies.insert("cmap", cmapff->getNumMaps());

            // we can now record this as a perturbable molecule
            // in the lambda lever. The returned index is the
            // index of this perturbable molecule in the list
            // of perturbable molecules (e.g. the first perturbable
            // molecule we find has index 0)
            auto pert_idx = lambda_lever.addPerturbableMolecule(mol,
                                                                start_indicies,
                                                                map);

            // and we can record the map from the molecule index
            // to the perturbable molecule index
            idx_to_pert_idx.insert(i, pert_idx);
        }

        // Copy in all of the atom (particle) parameters. These
        // are the masses, charge and LJ parameters.
        // There is a different code path depending on whether
        // or not there are any perturbable molecules, and
        // this particular molecule is perturbable
        auto masses_data = mol.masses.constData();
        auto cljs_data = mol.cljs.constData();
        auto alphas_data = mol.alphas.constData();
        auto kappas_data = mol.kappas.constData();

        if (any_perturbable and mol.isPerturbable())
        {
            // This is a perturbable molecule and we're modelling perturbations
            for (int j = 0; j < mol.molinfo.nAtoms(); ++j)
            {
                const bool is_from_ghost = mol.from_ghost_idxs.contains(j);
                const bool is_to_ghost = mol.to_ghost_idxs.contains(j);

                // add the particle - the OpenMMMolecule has already
                // ensured that the largest of the reference or perturbed
                // masses is used
                const int atom_index = start_index + j;

                // NEED TO UPDATE FIXED ATOMS WITH FIELD ATOMS INDEXES!!!
                if (fixed_atoms.contains(atom_index))
                {
                    // this is a fixed (zero mass) atom
                    system.addParticle(0.0);
                }
                else
                {
                    // this is a mobile atom (if its mass is > 0)
                    system.addParticle(masses_data[j]);
                }

                // now the reference CLJ parameters
                const auto &clj = cljs_data[j];

                // make sure that charges are added here - if all are zero,
                // the NonbondedForce will not include support for charge!
                double charge = boost::get<0>(clj);

                if (charge == 0.0)
                {
                    charge = 1.0e-6;
                }

                // reduced_q
                custom_params[0] = charge;
                // half_sigma
                custom_params[1] = 0.5 * boost::get<1>(clj);
                // two_sqrt_epsilon
                custom_params[2] = 2.0 * std::sqrt(boost::get<2>(clj));
                // alpha
                custom_params[3] = alphas_data[j];
                // kappa
                custom_params[4] = kappas_data[j];

                // Add the particle to the ghost and nonghost forcefields
                ghost_ghostff->addParticle(custom_params);
                ghost_nonghostff->addParticle(custom_params);

                real_atoms.append(atom_index);

                if (is_from_ghost or is_to_ghost)
                {
                    // this is a ghost atom! We need to record this
                    // fact and make sure that we don't calculate
                    // the LJ energy using the standard cljff
                    ghost_atoms.append(atom_index);

                    if (is_from_ghost)
                    {
                        from_ghost_idxs.append(atom_index);
                    }
                    else
                    {
                        to_ghost_idxs.append(atom_index);
                    }

                    // don't include the LJ energy as this will be
                    // calculated using the ghost forcefields
                    // (the ghost forcefields include a coulomb term
                    //  that subtracts from whatever was calculated here)
                    cljff->addParticle(charge, 0.0, 0.0);
                }
                else
                {
                    // this isn't a ghost atom. Record this fact and
                    // just add it to the standard cljff as normal
                    cljff->addParticle(charge, boost::get<1>(clj),
                                       boost::get<2>(clj));
                    non_ghost_atoms.append(atom_index);
                }
            }
        }
        else
        {
            // Code path if this isn't a perturbable molecule or
            // we don't want to model perturbations
            for (int j = 0; j < mol.molinfo.nAtoms(); ++j)
            {
                // Add the particle to the system
                const int atom_index = start_index + j;

                // NEED TO UPDATE FIXED ATOMS WITH FIELD ATOMS INDEXES!!!
                if (fixed_atoms.contains(atom_index))
                {
                    // this is a fixed (zero mass) atom
                    system.addParticle(0.0);
                }
                else
                {
                    // this is a mobile atom (if its mass is > 0)
                    system.addParticle(masses_data[j]);
                }

                // Get the particle CLJ parameters
                const auto &clj = cljs_data[j];

                // Add the particle to the standard CLJ forcefield
                cljff->addParticle(boost::get<0>(clj), boost::get<1>(clj), boost::get<2>(clj));

                real_atoms.append(atom_index);

                // We need to add this molecule to the ghost and ghost
                // forcefields if there are any perturbable molecules
                if (any_perturbable)
                {
                    // reduced charge
                    custom_params[0] = boost::get<0>(clj);
                    // half_sigma
                    custom_params[1] = 0.5 * boost::get<1>(clj);
                    // two_sqrt_epsilon
                    custom_params[2] = 2.0 * std::sqrt(boost::get<2>(clj));
                    // alpha - is zero for non-ghost atoms
                    custom_params[3] = 0.0;
                    // kappa - is 0 for non-ghost atoms
                    custom_params[4] = 0.0;
                    ghost_ghostff->addParticle(custom_params);
                    ghost_nonghostff->addParticle(custom_params);
                    non_ghost_atoms.append(atom_index);
                }
            }
        }
        if (mol.has_vs)
        {
            int start_vs = start_index + mol.molinfo.nAtoms();

            for (int k = 0; k < mol.n_vs; ++k)
            {
                SireBase::Properties vs_params = mol.vs_properties.property(std::to_string(k).c_str()).asA<SireBase::Properties>();
                // Add parameters to system
                // Virtual sites with non-zero LJ interactions are not supported
                const int atom_index = start_vs + k;
                system.addParticle(0.0);

                // Calculate virtual site parameters
                SireBase::PropertyList indices = vs_params.property("vs_indices").asAnArray();
                std::vector<int> indices_vec = {};
                for (int a = 0; a < indices.size(); ++a)
                {
                    indices_vec.push_back(indices.at(a).asAnInteger() + start_index);
                }
                int parent_idx = indices.at(0).asAnInteger();

                SireBase::PropertyList ows = vs_params.property("vs_ows").asAnArray();
                std::vector<double> ows_vec = {};
                for (int a = 0; a < ows.size(); ++a)
                {
                    ows_vec.push_back(ows.at(a).asADouble());
                }

                SireBase::PropertyList xs = vs_params.property("vs_xs").asAnArray();
                std::vector<double> xs_vec = {};
                for (int a = 0; a < xs.size(); ++a)
                {
                    xs_vec.push_back(xs.at(a).asADouble());
                }

                SireBase::PropertyList ys = vs_params.property("vs_ys").asAnArray();
                std::vector<double> ys_vec = {};
                for (int a = 0; a < ys.size(); ++a)
                {
                    ys_vec.push_back(ys.at(a).asADouble());
                }

                SireBase::PropertyList local = vs_params.property("vs_local").asAnArray();
                OpenMM::Vec3 local_vec = {local.at(0).asADouble(), local.at(1).asADouble(), local.at(2).asADouble()};

                OpenMM::LocalCoordinatesSite *new_vs = new OpenMM::LocalCoordinatesSite(indices_vec, ows_vec, xs_vec, ys_vec, local_vec);
                system.setVirtualSite(atom_index, new_vs);

                // Add to forcefield, depending on whether the system is perturbable
                // Note that VS with LJ parameters are currently not supported,
                // so epsilon and sigma are hard-coded to 0 in all cases
                double vs_charge = mol.vs_charges.at(k).asADouble();
                cljff->addParticle(vs_charge, 1.0, 0.0);

                if (any_perturbable and mol.isPerturbable())
                {
                    // reduced_q
                    custom_params[0] = vs_charge;
                    // half_sigma
                    custom_params[1] = 1.0;
                    // two_sqrt_epsilon
                    custom_params[2] = 0.0;
                    // alpha
                    custom_params[3] = alphas_data[mol.molinfo.nAtoms() + k];
                    // kappa
                    custom_params[4] = kappas_data[mol.molinfo.nAtoms() + k];

                    ghost_ghostff->addParticle(custom_params);
                    ghost_nonghostff->addParticle(custom_params);

                    const bool vs_to_ghost = mol.to_ghost_idxs.contains(parent_idx);
                    const bool vs_from_ghost = mol.from_ghost_idxs.contains(parent_idx);

                    // Append virtual sites to ghost atom list

                    if (vs_to_ghost)
                    {
                        ghost_atoms.append(atom_index);
                        to_ghost_idxs.append(atom_index);
                    }
                    else if (vs_from_ghost)
                    {
                        ghost_atoms.append(atom_index);
                        from_ghost_idxs.append(atom_index);
                    }
                    else
                    {
                        // the parent isn't a ghost, so this virtual site must
                        // join the non-ghost group, else its interaction with
                        // any ghost atom would be left hard
                        non_ghost_atoms.append(atom_index);
                    }
                }
                else if (any_perturbable)
                {
                    // Add to ghost FFs if necessary
                    custom_params = {vs_charge, 1.0, 0.0, 0.0, 0.0};
                    ghost_ghostff->addParticle(custom_params);
                    ghost_nonghostff->addParticle(custom_params);
                    non_ghost_atoms.append(atom_index);
                }
            }
        }

        // Register virtual sites (OPC, TIP4P, TIP5P, …).
        // setVirtualSite() must be called after all particles have been added
        // to the System but before the Context is created.
        for (const auto &vs : mol.virtual_sites)
        {
            const int vsite_atom = vs.vsite_idx + start_index;
            const int p1 = vs.p1_idx + start_index;
            const int p2 = vs.p2_idx + start_index;
            const int p3 = vs.p3_idx + start_index;

            if (vs.type == VirtualSiteInfo::ThreeParticleAverage)
            {
                system.setVirtualSite(vsite_atom,
                                      new OpenMM::ThreeParticleAverageSite(
                                          p1, p2, p3, vs.w1, vs.w2, vs.w3));
            }
            else
            {
                system.setVirtualSite(vsite_atom,
                                      new OpenMM::OutOfPlaneSite(
                                          p1, p2, p3, vs.w12, vs.w13, vs.wCross));
            }
        }

        // now add all of the bond parameters
        for (const auto &bond : mol.bond_params)
        {
            bondff->addBond(boost::get<0>(bond) + start_index,
                            boost::get<1>(bond) + start_index,
                            boost::get<2>(bond), boost::get<3>(bond));
        }

        // now add all of the angles
        for (const auto &ang : mol.ang_params)
        {
            angff->addAngle(boost::get<0>(ang) + start_index,
                            boost::get<1>(ang) + start_index,
                            boost::get<2>(ang) + start_index,
                            boost::get<3>(ang), boost::get<4>(ang));
        }

        // now add all of the dihedrals and impropers
        for (const auto &dih : mol.dih_params)
        {
            dihff->addTorsion(boost::get<0>(dih) + start_index,
                              boost::get<1>(dih) + start_index,
                              boost::get<2>(dih) + start_index,
                              boost::get<3>(dih) + start_index,
                              boost::get<4>(dih), boost::get<5>(dih), boost::get<6>(dih));
        }

        // now add all of the CMAP torsions
        // CMAP defines two consecutive dihedrals sharing atoms 1-3:
        //   phi: atom0-atom1-atom2-atom3
        //   psi: atom1-atom2-atom3-atom4
        if (any_perturbable and mol.isPerturbable())
        {
            // perturbable molecules get a dedicated map per CMAP torsion
            // (so the map values can be updated at each lambda step)
            for (const auto &cmap : mol.cmap_params)
            {
                const auto &param = boost::get<5>(cmap);
                // Apply the same AMBER→OpenMM grid transformation used by OpenMM's
                // amber_file_parser.py: cyclic N/2 shift in both axes with phi↔psi swap.
                // idx = ngrid*((j+ngrid//2)%ngrid)+((i+ngrid//2)%ngrid)
                // where i=phi (outer/slow) and j=psi (inner/fast) in the output.
                const auto flat_in = param.grid().toColumnMajorVector();
                const int N = param.nRows();

                std::vector<double> energy(N * N);

                for (int phi = 0; phi < N; ++phi)
                {
                    for (int psi = 0; psi < N; ++psi)
                    {
                        const int src = ((psi + N / 2) % N) * N + ((phi + N / 2) % N);
                        energy[phi * N + psi] = flat_in[src] * cmap_k_to_openmm;
                    }
                }

                const int map_index = cmapff->addMap(N, energy);

                cmapff->addTorsion(map_index,
                                   boost::get<0>(cmap) + start_index,
                                   boost::get<1>(cmap) + start_index,
                                   boost::get<2>(cmap) + start_index,
                                   boost::get<3>(cmap) + start_index,
                                   boost::get<1>(cmap) + start_index,
                                   boost::get<2>(cmap) + start_index,
                                   boost::get<3>(cmap) + start_index,
                                   boost::get<4>(cmap) + start_index);
            }
        }
        else
        {
            // non-perturbable molecules share maps (deduplicated by CMAPParameter)
            for (const auto &cmap : mol.cmap_params)
            {
                const auto &param = boost::get<5>(cmap);
                int map_index;

                if (shared_cmap_map_indices.contains(param))
                {
                    map_index = shared_cmap_map_indices[param];
                }
                else
                {
                    // Apply the same AMBER→OpenMM grid transformation used by OpenMM's
                    // amber_file_parser.py: cyclic N/2 shift in both axes with phi↔psi swap.
                    // idx = ngrid*((j+ngrid//2)%ngrid)+((i+ngrid//2)%ngrid)
                    // where i=phi (outer/slow) and j=psi (inner/fast) in the output.
                    const auto flat_in = param.grid().toColumnMajorVector();
                    const int N = param.nRows();

                    std::vector<double> energy(N * N);

                    for (int phi = 0; phi < N; ++phi)
                    {
                        for (int psi = 0; psi < N; ++psi)
                        {
                            const int src = ((psi + N / 2) % N) * N + ((phi + N / 2) % N);
                            energy[phi * N + psi] = flat_in[src] * cmap_k_to_openmm;
                        }
                    }

                    map_index = cmapff->addMap(N, energy);
                    shared_cmap_map_indices.insert(param, map_index);
                }

                cmapff->addTorsion(map_index,
                                   boost::get<0>(cmap) + start_index,
                                   boost::get<1>(cmap) + start_index,
                                   boost::get<2>(cmap) + start_index,
                                   boost::get<3>(cmap) + start_index,
                                   boost::get<1>(cmap) + start_index,
                                   boost::get<2>(cmap) + start_index,
                                   boost::get<3>(cmap) + start_index,
                                   boost::get<4>(cmap) + start_index);
            }
        }

        for (const auto &constraint : mol.constraints)
        {
            const auto atom0 = boost::get<0>(constraint);
            const auto atom1 = boost::get<1>(constraint);

            const auto mass0 = system.getParticleMass(atom0 + start_index);
            const auto mass1 = system.getParticleMass(atom1 + start_index);

            if (mass0 != 0 and mass1 != 0)
            {

                system.addConstraint(atom0 + start_index,
                                     atom1 + start_index,
                                     boost::get<2>(constraint));
            }
            // else we will need to think about how to constrain bonds
            // involving fixed atoms. Could we fix the other atom too?
        }

        start_index += mol.masses.count();
        if (mol.has_vs)
        {
            start_index += mol.n_vs;
        }
    }

    /// Finally tell the ghost forcefields about the ghost and non-ghost
    /// interaction groups, so that they can correctly calculate the
    /// ghost/ghost and ghost/non-ghost energies
    if (ghost_ghostff != 0 and ghost_nonghostff != 0)
    {
        // set up the interaction groups - ghost / non-ghost
        //                                 ghost / ghost
        std::set<int> ghost_atoms_set(ghost_atoms.begin(), ghost_atoms.end());
        std::set<int> non_ghost_atoms_set(non_ghost_atoms.begin(), non_ghost_atoms.end());
        ghost_ghostff->addInteractionGroup(ghost_atoms_set, ghost_atoms_set);
        ghost_nonghostff->addInteractionGroup(ghost_atoms_set, non_ghost_atoms_set);
    }

#ifdef SIRE_USE_CUSTOMVOLUMEFORCE
    // Register GCMC water atom indices with the lambda lever and pre-compute the
    // fixed LRC coefficients (lrc_w_solute and lrc_ww_half) for the gcmc-lrc force.
    if (is_gcmc && use_dispersion_correction && ffinfo.hasCutoff() && ffinfo.space().isPeriodic())
    {
        auto gcmc_lrc_ff = lambda_lever.getForce<OpenMM::CustomVolumeForce>("gcmc-lrc", system);
        if (gcmc_lrc_ff != nullptr)
        {
            const double cutoff = cljff->getCutoffDistance();
            const double rc3 = cutoff * cutoff * cutoff;
            const double rc9 = rc3 * rc3 * rc3;
            const double four_pi = 4.0 * SireMaths::pi;

            // All GCMC waters (real + virtual buffer) are excluded from the background
            // LRC and tracked by n_w instead. Any water can be swapped in or out.
            const auto water_result = mols.search("water");
            QSet<MolNum> water_mol_nums;
            for (const auto &view : water_result.views())
                water_mol_nums.insert(view.data().number());

            // Collect OpenMM atom indices for all water molecules.
            QVector<int> water_atom_indices;
            for (int i = 0; i < nmols; ++i)
            {
                if (!water_mol_nums.contains(mols[i].number()))
                    continue;
                const int mol_start = start_indexes[i];
                const int mol_natoms = openmm_mols_data[i].masses.count();
                for (int j = mol_start; j < mol_start + mol_natoms; ++j)
                    water_atom_indices.append(j);
            }

            lambda_lever.setGCMCWaterAtoms(water_atom_indices);

            // Pre-compute lrc_w_solute (per active water molecule, interaction with
            // all non-water atoms: protein, ligand, ions) and lrc_ww_half (per active
            // water-molecule pair, halved). FEP ghost atoms have epsilon=0 and
            // contribute zero automatically.
            // n_w starts at n_all_waters - num_gcmc_waters (initially active count).
            QSet<int> water_set(water_atom_indices.begin(), water_atom_indices.end());

            // Collect (sigma, epsilon) for water atom types and non-water solute atoms.
            // Real waters are also in the GCMC pool so solute = protein + ligand + ions.
            std::map<std::pair<double, double>, int> water_class_counts;
            std::map<std::pair<double, double>, int> solute_class_counts;
            for (int i = 0; i < cljff->getNumParticles(); ++i)
            {
                double charge, sigma, epsilon;
                cljff->getParticleParameters(i, charge, sigma, epsilon);
                if (epsilon == 0.0)
                    continue;
                if (water_set.contains(i))
                    water_class_counts[{sigma, epsilon}]++;
                else
                    solute_class_counts[{sigma, epsilon}]++;
            }

            // lrc_ww_half: half the LRC coefficient for one water-molecule pair.
            // Sum over all water-atom-type pairs within a molecule pair.
            // Each molecule pair contributes once (factor 1/2 already in the name).
            const int n_water_mols = water_mol_nums.size();
            double lrc_ww = 0.0;
            // diagonal water-water class pairs (same type within a water molecule pair)
            for (const auto &[key, n] : water_class_counts)
            {
                // n atoms of this type spread across n_water_mols molecules:
                // per-mol count = n / n_water_mols
                const double per_mol = static_cast<double>(n) / n_water_mols;
                const double n_pairs = per_mol * per_mol;
                const double sig2 = key.first * key.first;
                const double sig6 = sig2 * sig2 * sig2;
                const double eps_pair = 4.0 * key.second;
                lrc_ww += n_pairs * four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
            }
            // off-diagonal water-water class pairs
            for (auto it1 = water_class_counts.cbegin(); it1 != water_class_counts.cend(); ++it1)
            {
                auto it2 = it1;
                for (++it2; it2 != water_class_counts.cend(); ++it2)
                {
                    const double per_mol_1 = static_cast<double>(it1->second) / n_water_mols;
                    const double per_mol_2 = static_cast<double>(it2->second) / n_water_mols;
                    const double sigma_ij = 0.5 * (it1->first.first + it2->first.first);
                    const double eps_pair = 4.0 * std::sqrt(it1->first.second * it2->first.second);
                    const double sig2 = sigma_ij * sigma_ij;
                    const double sig6 = sig2 * sig2 * sig2;
                    lrc_ww += 2.0 * per_mol_1 * per_mol_2 * four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
                }
            }
            const double lrc_ww_half = 0.5 * lrc_ww;

            // lrc_w_solute: LRC coefficient for one water molecule with all solute atoms.
            double lrc_w_solute = 0.0;
            for (const auto &[wkey, wn] : water_class_counts)
            {
                const double per_mol_w = static_cast<double>(wn) / n_water_mols;
                for (const auto &[skey, sn] : solute_class_counts)
                {
                    const double sigma_ij = 0.5 * (wkey.first + skey.first);
                    const double eps_pair = 4.0 * std::sqrt(wkey.second * skey.second);
                    const double sig2 = sigma_ij * sigma_ij;
                    const double sig6 = sig2 * sig2 * sig2;
                    lrc_w_solute += per_mol_w * sn * four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
                }
            }

            // Update the CustomVolumeForce default parameter values so they are
            // correct when the OpenMM Context is created.
            // n_w starts at the number of initially active waters (total - buffer).
            const double n_w_initial = static_cast<double>(n_water_mols - num_gcmc_waters);
            for (int p = 0; p < gcmc_lrc_ff->getNumGlobalParameters(); ++p)
            {
                const auto &name = gcmc_lrc_ff->getGlobalParameterName(p);
                if (name == "n_w")
                    gcmc_lrc_ff->setGlobalParameterDefaultValue(p, n_w_initial);
                else if (name == "lrc_w_solute")
                    gcmc_lrc_ff->setGlobalParameterDefaultValue(p, lrc_w_solute);
                else if (name == "lrc_ww_half")
                    gcmc_lrc_ff->setGlobalParameterDefaultValue(p, lrc_ww_half);
            }
        }
    }
#endif // SIRE_USE_CUSTOMVOLUMEFORCE

    // see if we want to remove COM motion
    const auto com_remove_prop = map["com_reset_frequency"];

    if (com_remove_prop.hasValue())
    {
        const int freq = com_remove_prop.value().asAnInteger();

        if (freq > 0)
        {
            OpenMM::CMMotionRemover *com_remover = new OpenMM::CMMotionRemover(freq);
            system.addForce(com_remover);
        }
    }

    /// Stage 5 is complete. We have added all of the parameter data
    /// for the molecules to the OpenMM forces

    // Only register the CMAP force if terms were actually added during the
    // molecule loop. An empty CMAPTorsionForce wastes a force-group slot and
    // launches a zero-work kernel on every step.
    if (cmapff->getNumMaps() > 0)
    {
        cmapff->setForceGroup(force_group_counter);
        lambda_lever.setForceIndex("cmap", system.addForce(cmapff));
        lambda_lever.setForceGroup("cmap", force_group_counter++);
        lambda_lever.addLever("cmap_grid");
    }
    else
    {
        delete cmapff;
        cmapff = nullptr;
    }

    ///
    /// Stage 6 - Set up the exceptions and perturbable constraints
    ///
    /// We now have to add all of the exceptions to the non-bonded
    /// forces (including the ghost forces). Exceptions are overrides
    /// that replace or switch off pair-pair energies between
    /// pairs of particles. This part of the code is the slowest
    /// of the entire function, as it involves lots of atom-atom
    /// pair loops and can create a large exception list
    ///
    /// We will also add all of the perturbable constraints here
    ///
    /// (we need to remember which ghost-ghost interactions we have
    ///  excluded, so that we don't double-exclude them later)
    QSet<IndexPair> excluded_ghost_pairs;
    excluded_ghost_pairs.reserve((n_ghost_atoms * n_ghost_atoms) / 2);

    for (int i = 0; i < nmols; ++i)
    {
        int start_index = start_indexes[i];
        const auto &mol = openmm_mols_data[i];
        auto cljs_data = mol.cljs.constData();

        QVector<boost::tuple<int, int>> exception_idxs;
        QVector<int> constraint_idxs;

        const bool is_perturbable = any_perturbable and mol.isPerturbable();

        // Build local sets of ring-breaking/making pairs (molecule-local
        // indices) for fast lookup during exception processing.
        QSet<IndexPair> rb_pairs_local, rm_pairs_local;
        // Per-exception index arrays for ring-break/make CLJ exceptions.
        // Filled alongside exception_idxs; (-1,-1) for non-ring pairs.
        QVector<boost::tuple<int, int>> rb_exception_idxs;
        QVector<boost::tuple<int, int>> rm_exception_idxs;
        QVector<boost::tuple<qint32, qint32>> rf_exception_idxs;
        int rb_bond_count = 0;
        int rm_bond_count = 0;
        if (is_perturbable)
        {
            for (const auto &p : mol.ring_breaking_pairs)
                rb_pairs_local.insert(IndexPair(p.first, p.second));
            for (const auto &p : mol.ring_making_pairs)
                rm_pairs_local.insert(IndexPair(p.first, p.second));
            rb_exception_idxs = QVector<boost::tuple<int, int>>(
                mol.exception_params.count(), boost::make_tuple(-1, -1));
            rm_exception_idxs = QVector<boost::tuple<int, int>>(
                mol.exception_params.count(), boost::make_tuple(-1, -1));
        }

        if (is_perturbable)
        {
            exception_idxs = QVector<boost::tuple<int, int>>(mol.exception_params.count(),
                                                             boost::make_tuple(-1, -1));
            constraint_idxs = QVector<int>(mol.perturbable_constraints.count(), -1);

            // do all of the perturbable constraints
            for (int j = 0; j < mol.perturbable_constraints.count(); ++j)
            {
                const auto &constraint = mol.perturbable_constraints[j];

                const auto atom0 = boost::get<0>(constraint);
                const auto atom1 = boost::get<1>(constraint);

                const auto mass0 = system.getParticleMass(atom0 + start_index);
                const auto mass1 = system.getParticleMass(atom1 + start_index);

                if (mass0 != 0 and mass1 != 0)
                {
                    // add the constraint using the reference state length
                    auto idx = system.addConstraint(atom0 + start_index,
                                                    atom1 + start_index,
                                                    boost::get<2>(constraint));

                    constraint_idxs[j] = idx;
                }
            }
        }

        for (int j = 0; j < mol.exception_params.count(); ++j)
        {
            const auto &param = mol.exception_params[j];

            const auto atom0 = boost::get<0>(param);
            const auto atom1 = boost::get<1>(param);
            const auto coul_14_scale = boost::get<2>(param);
            const auto lj_14_scale = boost::get<3>(param);

            auto p = mol.getException(atom0, atom1,
                                      start_index,
                                      coul_14_scale,
                                      lj_14_scale);

            if (is_perturbable)
            {
                const bool atom0_is_ghost = mol.isGhostAtom(atom0);
                const bool atom1_is_ghost = mol.isGhostAtom(atom1);

                int idx = -1;
                int nbidx = -1;

                bool is_ring_breaking = rb_pairs_local.contains(IndexPair(atom0, atom1));
                bool is_ring_making = rm_pairs_local.contains(IndexPair(atom0, atom1));

                if (atom0_is_ghost or atom1_is_ghost)
                {
                    // don't add ring-breaking/making forces for pairs involving ghost atoms,
                    // since the GhostNonbondedForce already provides a softcore interaction
                    // for these pairs.
                    is_ring_breaking = false;
                    is_ring_making = false;

                    // Whether this is a to/from ghost interaction.
                    auto to_from_ghost = (from_ghost_idxs.contains(atom0) and to_ghost_idxs.contains(atom1)) or
                                         (from_ghost_idxs.contains(atom1) and to_ghost_idxs.contains(atom0));

                    // don't include the LJ term, as this is calculated
                    // elsewhere - note that we need to use 1e-9 to
                    // make sure that OpenMM doesn't eagerly remove
                    // this, and cause "changed excluded atoms" warnings.
                    // To/from ghosts never interact, and have no ghost-14
                    // term to soften their Coulomb, so it is zeroed.
                    idx = cljff->addException(boost::get<0>(p), boost::get<1>(p),
                                              to_from_ghost ? 0.0 : boost::get<2>(p),
                                              1e-9, 1e-9, true);

                    // Whether a ghost-14 slot is needed is decided here, once,
                    // for the lifetime of the OpenMM::CustomBondForce - bonds
                    // can't be added to it later, only updated. coul_14_scl/
                    // lj_14_scl are this pair's state0 scale only; also check
                    // the aligned state1 entry at the same index, since a pair
                    // can be fully excluded in one end state's connectivity
                    // and fully (or partially) unmasked in the other - e.g.
                    // a 1-3 pair that becomes unmasked once a ring-breaking
                    // bond removes the path between them. Missing this means
                    // the pair is permanently excluded from ghost/non-ghost
                    // and ghost/ghost too (their exclusion lists are built
                    // from this same state0-only loop below), with no way to
                    // recover the real interaction at the end where it exists.
                    const auto &pert_param = mol.perturbed->exception_params[j];
                    const auto coul_14_scl1 = boost::get<2>(pert_param);
                    const auto lj_14_scl1 = boost::get<3>(pert_param);

                    if (not to_from_ghost and (coul_14_scl != 0 or lj_14_scl != 0 or
                                               coul_14_scl1 != 0 or lj_14_scl1 != 0))
                    {
                        // this is a 1-4 interaction that should be added
                        // to the ghost-14 forcefield
                        if (ghost_14ff != 0)
                        {
                            // parameters are q, sigma, four_epsilon, alpha(0) and kappa(1)
                            std::vector<double> params14 =
                                {boost::get<2>(p), boost::get<3>(p),
                                 4.0 * boost::get<4>(p), 0.0, 1.0};

                            if (params14[0] == 0)
                                // cannot use zero params in case they are
                                // eagerly removed
                                params14[0] = 1e-9;

                            if (params14[1] == 0)
                                params14[1] = 1e-9;

                            nbidx = ghost_14ff->addBond(boost::get<0>(p),
                                                        boost::get<1>(p),
                                                        params14);
                        }
                    }

                    if (atom0_is_ghost and atom1_is_ghost)
                    {
                        // remember that this ghost-ghost interaction is already excluded
                        excluded_ghost_pairs.insert(IndexPair(boost::get<0>(p), boost::get<1>(p)));
                    }
                }
                else if (is_ring_breaking or is_ring_making)
                {
                    // LJ stays at 1e-9 throughout: the ring-break/make CustomBondForce
                    // provides the full softcore LJ. The Coulomb charge is initialised
                    // to the correct value for each direction so the NonbondedForce
                    // carries the right hard Coulomb from the start (with a separate
                    // reaction field correction).
                    // nbidx stays -1 (no ghost-14 bond for ring-break/make pairs).

                    if (is_ring_breaking and ring_breaking_ff != 0)
                    {
                        // LJ parameters from the nonbonded end state (λ=1,
                        // perturbed), where the bond is absent and the pair
                        // interacts normally. Coulomb is handled by the CLJ
                        // exception via the coul_kappa lever in lambdalever.cpp,
                        // not per-bond parameters.
                        auto pp = mol.perturbed->getException(
                            atom0, atom1, start_index, 1.0, 1.0);
                        std::vector<double> params_rb = {
                            boost::get<3>(pp),
                            4.0 * boost::get<4>(pp)};
                        if (params_rb[0] == 0)
                            params_rb[0] = 1e-9;
                        // Initial coul_kappa=0 for ring-break: charge starts at zero.
                        // Use 1e-9 to prevent OpenMM from pruning the exception.
                        idx = cljff->addException(boost::get<0>(p), boost::get<1>(p),
                                                  1e-9, 1e-9, 1e-9, true);
                        const int rb_idx = ring_breaking_ff->addBond(boost::get<0>(p),
                                                                     boost::get<1>(p),
                                                                     params_rb);
                        // the reaction field correction shares the bond index
                        if (ring_breaking_rff != 0)
                            ring_breaking_rff->addBond(boost::get<0>(p), boost::get<1>(p), {1e-9});
                        rb_exception_idxs[j] = boost::make_tuple(idx, rb_idx);
                        ++rb_bond_count;
                    }
                    else if (is_ring_making and ring_making_ff != 0)
                    {
                        // LJ parameters from the nonbonded end state (λ=0,
                        // reference), where the bond is absent. Coulomb is handled
                        // by the CLJ exception via the coul_kappa lever.
                        auto pp = mol.getException(
                            atom0, atom1, start_index, 1.0, 1.0);
                        std::vector<double> params_rm = {
                            boost::get<3>(pp),
                            4.0 * boost::get<4>(pp)};
                        if (params_rm[0] == 0)
                            params_rm[0] = 1e-9;
                        // Initial coul_kappa=1 for ring-make: charge starts at the
                        // full state0 charge product so the CLJ exception carries the
                        // correct hard Coulomb from the very first energy evaluation.
                        double init_charge = boost::get<2>(pp);
                        if (init_charge == 0)
                            init_charge = 1e-9;
                        idx = cljff->addException(boost::get<0>(p), boost::get<1>(p),
                                                  init_charge, 1e-9, 1e-9, true);
                        const int rm_idx = ring_making_ff->addBond(boost::get<0>(p),
                                                                   boost::get<1>(p),
                                                                   params_rm);
                        // the reaction field correction shares the bond index
                        if (ring_making_rff != 0)
                            ring_making_rff->addBond(boost::get<0>(p), boost::get<1>(p), {init_charge});
                        rm_exception_idxs[j] = boost::make_tuple(idx, rm_idx);
                        ++rm_bond_count;
                    }
                    else
                    {
                        // force not yet created (should not occur in practice)
                        idx = cljff->addException(boost::get<0>(p), boost::get<1>(p),
                                                  1e-9, 1e-9, 1e-9, true);
                    }

                    // Reset idx to -1 so the main exception_idxs guard skips
                    // these pairs — they are tracked separately via rb/rm_exception_idxs.
                    idx = -1;
                }
                else
                {
                    idx = cljff->addException(boost::get<0>(p), boost::get<1>(p),
                                              boost::get<2>(p), boost::get<3>(p),
                                              boost::get<4>(p), true);
                }

                // these are the indexes of the exception in the
                // non-bonded forcefields and also the ghost-14 forcefield
                exception_idxs[j] = boost::make_tuple(idx, nbidx);

                // an exception that is a normal pair in an end state needs the
                // reaction field correction there
                const auto &param1 = mol.perturbed->exception_params[j];

                if (exception_rff != 0 and idx >= 0 and
                    ((coul_14_scale == 1.0 and lj_14_scale == 1.0) or
                     (boost::get<2>(param1) == 1.0 and boost::get<3>(param1) == 1.0)))
                {
                    const int rf_idx = exception_rff->addBond(boost::get<0>(p), boost::get<1>(p), {0.0});
                    rf_exception_idxs.append(boost::make_tuple(j, rf_idx));
                }
            }
            else
            {
                cljff->addException(boost::get<0>(p), boost::get<1>(p),
                                    boost::get<2>(p), boost::get<3>(p),
                                    boost::get<4>(p), true);
            }

            // we need to make sure that the list of exclusions in
            // the NonbondedForce match those in the CustomNonbondedForces
            if (ghost_ghostff != 0)
            {
                ghost_ghostff->addExclusion(boost::get<0>(p), boost::get<1>(p));
                ghost_nonghostff->addExclusion(boost::get<0>(p), boost::get<1>(p));
            }
        }

        if (is_perturbable)
        {
            auto pert_idx = idx_to_pert_idx.value(i, openmm_mols.count() + 1);

            // Intramolecular ghost/ghost pairs are excluded from the cutoff
            // ghost forces. The hard Coulomb is an exception, corrected for
            // reaction field, and the soft-core terms are in the ghost/ghost
            // bond force.
            const auto ghost_pairs = mol.getGhostPairs();

            if (not ghost_pairs.isEmpty() and ghost_pairff != 0)
            {
                QVector<boost::tuple<qint32, qint32>> ghost_pair_idxs(ghost_pairs.count());

                for (int j = 0; j < ghost_pairs.count(); ++j)
                {
                    const auto atom0 = boost::get<0>(ghost_pairs[j]);
                    const auto atom1 = boost::get<1>(ghost_pairs[j]);

                    const auto &clj0 = mol.cljs.at(atom0);
                    const auto &clj1 = mol.cljs.at(atom1);

                    const double charge = boost::get<0>(clj0) * boost::get<0>(clj1);
                    double sigma = 0.5 * (boost::get<1>(clj0) + boost::get<1>(clj1));
                    double four_epsilon = 4.0 * std::sqrt(boost::get<2>(clj0) * boost::get<2>(clj1));

                    // cannot use zero params in case they are eagerly removed
                    if (sigma == 0)
                        sigma = 1e-9;

                    const int idx = cljff->addException(atom0 + start_index, atom1 + start_index,
                                                        charge, 1e-9, 1e-9, false);

                    std::vector<double> params = {charge, sigma, four_epsilon,
                                                  std::max(mol.alphas.at(atom0), mol.alphas.at(atom1)),
                                                  std::max(mol.kappas.at(atom0), mol.kappas.at(atom1))};

                    const int nbidx = ghost_pairff->addBond(atom0 + start_index, atom1 + start_index, params);

                    // both bond forces hold the same pairs, so share the index
                    if (ghost_pair_rff != 0)
                        ghost_pair_rff->addBond(atom0 + start_index, atom1 + start_index, {charge});

                    ghost_ghostff->addExclusion(atom0 + start_index, atom1 + start_index);
                    ghost_nonghostff->addExclusion(atom0 + start_index, atom1 + start_index);

                    ghost_pair_idxs[j] = boost::make_tuple(idx, nbidx);
                }

                lambda_lever.setGhostPairIndicies(pert_idx, ghost_pair_idxs);
            }

            lambda_lever.setExceptionIndicies(pert_idx,
                                              "clj", exception_idxs);

            if (not rf_exception_idxs.isEmpty())
                lambda_lever.setRFExceptionIndicies(pert_idx, rf_exception_idxs);
            if (rb_bond_count > 0)
                lambda_lever.setExceptionIndicies(pert_idx,
                                                  "ring-break", rb_exception_idxs);
            if (rm_bond_count > 0)
                lambda_lever.setExceptionIndicies(pert_idx,
                                                  "ring-make", rm_exception_idxs);
            lambda_lever.setConstraintIndicies(pert_idx,
                                               constraint_idxs);
        }

        // Exclusions/exceptions between virtual sites on the same atom, and with the parent atom
        if (mol.has_vs)
        {
            int n_atom_vs;
            int vs_start = start_index + mol.nAtoms();
            for (int a = 0; a < mol.nAtoms(); ++a)
            {
                SireBase::PropertyList atom_vs = mol.vs_parents.property(std::to_string(a).c_str()).asAnArray();
                n_atom_vs = atom_vs.size();
                for (int v0 = 0; v0 < atom_vs.size(); ++v0)
                {
                    int vs0_index = vs_start + atom_vs.at(v0).asAnInteger();
                    cljff->addException(vs0_index, start_index + a,
                                        0.0, 1,
                                        0, false);
                    if (ghost_ghostff != 0)
                    {
                        ghost_ghostff->addExclusion(vs0_index, start_index + a);
                        ghost_nonghostff->addExclusion(vs0_index, start_index + a);
                    }

                    for (int v1 = v0 + 1; v1 < atom_vs.size(); ++v1)
                    {
                        int vs1_index = vs_start + atom_vs.at(v1).asAnInteger();
                        cljff->addException(vs0_index, vs1_index,
                                            0.0, 1,
                                            0, false);
                        if (ghost_ghostff != 0)
                        {
                            ghost_ghostff->addExclusion(vs0_index, vs1_index);
                            ghost_nonghostff->addExclusion(vs0_index, vs1_index);
                        }
                    }
                }
            }
        }
    }

    // go through all of the ghost atoms and exclude interactions
    // between from_ghosts and to_ghosts
    for (const auto &from_ghost_idx : from_ghost_idxs)
    {
        // work out the molecule index for the from ghost atom
        int mol_from = 0;
        while (start_indexes[mol_from] <= from_ghost_idx and mol_from < nmols)
            mol_from++;

        for (const auto &to_ghost_idx : to_ghost_idxs)
        {
            // work out the molecule index for the to ghost atom
            int mol_to = 0;
            while (start_indexes[mol_to] <= to_ghost_idx and mol_to < nmols)
                mol_to++;

            if (not excluded_ghost_pairs.contains(IndexPair(from_ghost_idx, to_ghost_idx)))
            {
                // only exclude if we haven't already excluded this pair
                // and if the two atoms are in the same molecule
                if (mol_from == mol_to)
                {
                    ghost_ghostff->addExclusion(from_ghost_idx, to_ghost_idx);
                    ghost_nonghostff->addExclusion(from_ghost_idx, to_ghost_idx);
                    cljff->addException(from_ghost_idx, to_ghost_idx,
                                        0.0, 1e-9, 1e-9, false);
                }
            }
        }
    }

    // add exceptions for QM atoms in different molecules, since these can't
    // be removed via each molecule's intrascale. These are scaled by the lever.
    if (qmff != 0 and cljff != 0)
    {
        const auto qm_atoms = qmff->getAtoms();

        QVector<int> qm_mol_idxs(qm_atoms.count());

        for (int i = 0; i < qm_atoms.count(); ++i)
        {
            int mol_idx = 0;

            while (mol_idx + 1 < nmols and start_indexes[mol_idx + 1] <= qm_atoms[i])
                mol_idx++;

            qm_mol_idxs[i] = mol_idx;
        }

        QVector<qint32> qm_exception_idxs;

        for (int i = 0; i < qm_atoms.count(); ++i)
        {
            for (int j = i + 1; j < qm_atoms.count(); ++j)
            {
                if (qm_mol_idxs[i] == qm_mol_idxs[j])
                    continue;

                const int atom0 = qm_atoms[i];
                const int atom1 = qm_atoms[j];

                double q0, sig0, eps0;
                double q1, sig1, eps1;
                cljff->getParticleParameters(atom0, q0, sig0, eps0);
                cljff->getParticleParameters(atom1, q1, sig1, eps1);

                const double charge = q0 * q1;
                double sigma = 0.5 * (sig0 + sig1);
                double epsilon = std::sqrt(eps0 * eps1);

                // stop OpenMM from turning this exception into an exclusion
                if (charge == 0 and epsilon == 0)
                {
                    sigma = 1e-9;
                    epsilon = 1e-9;
                }

                qm_exception_idxs.append(cljff->addException(atom0, atom1,
                                                             charge, sigma,
                                                             epsilon, false));

                if (ghost_ghostff != 0)
                {
                    ghost_ghostff->addExclusion(atom0, atom1);
                    ghost_nonghostff->addExclusion(atom0, atom1);
                }
            }
        }

        lambda_lever.setQMExceptionIndicies(qm_exception_idxs);
    }

    // Stage 6 is complete. We have set up all of the exceptions. The
    // total energy / force calculated for the system should now be
    // correct.

    ///
    /// Stage 7 - Set up the restraints
    ///
    /// In this stage we set up all of the user-specified restraints.
    /// These give extra forces that are not defined in the list of
    /// molecules, and for which we need to know the indexes of
    /// all of the atoms (hence why we do this at the end)
    ///

    /// Some of the restraints will depend on fixed "anchor" atoms.
    /// This is the list of the coordinates of all of the anchor
    /// atoms (we will use this later when we get all coordinates
    /// and velocities)
    std::vector<OpenMM::Vec3> anchor_coords;

    if (map.specified("restraints"))
    {
        // All restraints are provided via the "restraints" key in the map.
        // This should either be a single Restraints object, or a
        // PropertyList - the easiest thing is to turn this into a
        // PropertyList first
        auto all_restraints = map["restraints"].value().asAnArray();

        // loop over all of the restraints groups and add them
        for (const auto &prop : all_restraints.toList())
        {
            if (not prop.read().isA<SireMM::Restraints>())
                throw SireError::invalid_cast(QObject::tr(
                                                  "Cannot convert an object of type %1 to a SireMM::Restraints")
                                                  .arg(prop.read().what()),
                                              CODELOC);

            // we now need to choose what to do based on the type of restraint...
            if (prop.read().isA<SireMM::DihedralRestraints>())
            {
                _add_dihedral_restraints(prop.read().asA<SireMM::DihedralRestraints>(),
                                         system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::AngleRestraints>())
            {
                _add_angle_restraints(prop.read().asA<SireMM::AngleRestraints>(),
                                      system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::PositionalRestraints>())
            {
                _add_positional_restraints(prop.read().asA<SireMM::PositionalRestraints>(),
                                           system, lambda_lever, anchor_coords, start_index, real_atoms,
                                           force_group_counter);
            }
            else if (prop.read().isA<SireMM::MorsePotentialRestraints>())
            {
                _add_morse_potential_restraints(prop.read().asA<SireMM::MorsePotentialRestraints>(),
                                                system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::RMSDRestraints>())
            {
                _add_rmsd_restraints(prop.read().asA<SireMM::RMSDRestraints>(),
                                     system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::BondRestraints>())
            {
                _add_bond_restraints(prop.read().asA<SireMM::BondRestraints>(),
                                     system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::InverseBondRestraints>())
            {
                _add_inverse_bond_restraints(prop.read().asA<SireMM::InverseBondRestraints>(),
                                             system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::FlatBottomBondRestraints>())
            {
                _add_flat_bottom_bond_restraints(prop.read().asA<SireMM::FlatBottomBondRestraints>(),
                                                 system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
            else if (prop.read().isA<SireMM::BoreschRestraints>())
            {
                _add_boresch_restraints(prop.read().asA<SireMM::BoreschRestraints>(),
                                        system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
        }
    }
    if (map.specified("coalchemical_restraints"))
    {
        // All restraints are provided via the "coalchemical_restraints" key in the map.
        // This should either be a single Restraints object, or a
        // PropertyList - the easiest thing is to turn this into a
        // PropertyList first
        auto all_restraints = map["coalchemical_restraints"].value().asAnArray();

        // loop over all of the restraints groups and add them
        for (const auto &prop : all_restraints.toList())
        {
            if (not prop.read().isA<SireMM::Restraints>())
                throw SireError::invalid_cast(QObject::tr(
                                                  "Cannot convert an object of type %1 to a SireMM::Restraints")
                                                  .arg(prop.read().what()),
                                              CODELOC);

            // we now need to choose what to do based on the type of restraint...
            if (prop.read().isA<SireMM::InverseBondRestraints>())
            {
                _add_inverse_bond_restraints(prop.read().asA<SireMM::InverseBondRestraints>(),
                                             system, lambda_lever, start_index, real_atoms, force_group_counter);
            }
        }
    }

    // Replace the completed clj force with cuPotential's equivalent, if requested.
    if (map.specified("use_cupotential") and map["use_cupotential"].value().asABoolean())
    {
#ifdef SIRE_USE_CUPOTENTIAL
        _convert_clj_to_cupotential(system, lambda_lever);
#else
        throw SireError::unsupported(QObject::tr(
                                         "'use_cupotential' was requested, but this version of Sire was "
                                         "built without cuPotential support. Rebuild with "
                                         "SIRE_CUPOTENTIAL_DIR set."),
                                     CODELOC);
#endif
    }

    ///
    /// Stage 8 - Copy across the coordinates and velocities
    ///
    /// In this final(!) stage we copy out all of the atoms (and anchors)
    /// coordinates and velocities so that they can be returned
    /// as metadata to be added to the OpenMM integrator
    ///

    // shared pointer to these coorindates and velocities
    std::shared_ptr<std::vector<OpenMM::Vec3>> coords, vels;

    const int natoms = start_index;
    const int nanchors = anchor_coords.size();

    // allocate memory
    coords.reset(new std::vector<OpenMM::Vec3>(natoms + nanchors));
    vels.reset(new std::vector<OpenMM::Vec3>(natoms + nanchors));

    auto coords_data = coords->data();
    auto vels_data = vels->data();

    const int *start_indexes_data = start_indexes.constData();

    // now copy the atomic data into the arrays
    if (SireBase::should_run_in_parallel(nmols, map))
    {
        tbb::parallel_for(tbb::blocked_range<int>(0, nmols), [&](tbb::blocked_range<int> r)
                          {
                for (int i=r.begin(); i<r.end(); ++i)
                {
                    const int start_index = start_indexes_data[i];
                    const auto &mol = openmm_mols_data[i];
                    mol.copyInCoordsAndVelocities(coords_data + start_index,
                                                  vels_data + start_index);
                    if (mol.has_vs)
                    {
                        // Initiate all VS with zero coords, as they will need to be
                        // calculated in the openmm context anyway
                        for (int vs = 0; vs < mol.n_vs; ++vs)
                        {
                            coords_data[start_index+mol.nAtoms()+vs] = OpenMM::Vec3(0,0,0);
                            vels_data[start_index+mol.nAtoms()+vs] = OpenMM::Vec3(0,0,0);
                        }
                    }
                } });
    }
    else
    {
        for (int i = 0; i < nmols; ++i)
        {
            const int start_index = start_indexes_data[i];
            const auto &mol = openmm_mols_data[i];
            mol.copyInCoordsAndVelocities(coords_data + start_index,
                                          vels_data + start_index);
            if (mol.has_vs)
            {
                for (int vs = 0; vs < mol.n_vs; ++vs)
                {
                    coords_data[start_index + mol.nAtoms() + vs] = OpenMM::Vec3(0, 0, 0);
                    vels_data[start_index + mol.nAtoms() + vs] = OpenMM::Vec3(0, 0, 0);
                }
            }
        }
    }

    // now copy in the positions of the anchors
    if (nanchors > 0)
    {
        for (int i = 0; i < nanchors; ++i)
        {
            coords_data[natoms + i] = anchor_coords[i];
            vels_data[natoms + i] = OpenMM::Vec3(0, 0, 0);
        }
    }

    // All done - we can return the metadata
    return OpenMMMetaData(SireMol::SelectorM<SireMol::Atom>(order_of_added_atoms),
                          coords, vels, boxvecs, lambda_lever);
}
