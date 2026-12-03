#ifndef SIREOPENMM_QMSELECTION_H
#define SIREOPENMM_QMSELECTION_H

#include "SireError/errors.h"
#include "SireMaths/vector.h"
#include "SireVol/space.h"

#include "qmmm.h"

#include "openmm/Vec3.h"

#include <QHash>
#include <QSet>
#include <QVector>

#include <functional>
#include <limits>
#include <vector>

namespace SireOpenMM
{
    // The MM atoms within the QM/MM cutoff, with their charges scaled by the switching function.
    struct QMSelection
    {
        QVector<SireMaths::Vector> xyz;
        QVector<double> charges;
        QVector<double> charges_unscaled;
        QVector<int> idxs;
        QVector<double> dists;
        QVector<SireMaths::Vector> nearest_qm_vecs;
        QVector<int> nearest_qm_idxs;
    };

    // Select the MM atoms within the cutoff of the nearest QM atom, imaged about the centre,
    // scaling their charges by the switching function at that distance.
    inline QMSelection selectQMAtoms(const std::vector<OpenMM::Vec3> &positions,
                                     const QVector<int> &candidates,
                                     const QVector<double> &charges,
                                     const SireVol::Space &space,
                                     const SireMaths::Vector &center,
                                     const QVector<SireMaths::Vector> &qm_vecs,
                                     const QVector<int> &qm_idxs,
                                     double cutoff,
                                     const std::function<double(double)> &switching_function,
                                     QSet<int> *neighbour_list = nullptr,
                                     double neighbour_list_cutoff = 0.0)
    {
        using SireMaths::Vector;

        QMSelection selection;

        for (const auto i : candidates)
        {
            const Vector mm_vec(10 * positions[i][0], 10 * positions[i][1], 10 * positions[i][2]);

            double min_dist = std::numeric_limits<double>::max();
            Vector nearest_qm_vec;
            int nearest_qm_idx = -1;

            for (int j = 0; j < qm_vecs.size(); ++j)
            {
                const auto dist = space.calcDist(mm_vec, qm_vecs[j]);
                if (dist < min_dist)
                {
                    min_dist = dist;
                    nearest_qm_vec = qm_vecs[j];
                    nearest_qm_idx = qm_idxs[j];
                }
            }

            if (neighbour_list and min_dist < neighbour_list_cutoff)
                neighbour_list->insert(i);

            if (min_dist >= cutoff)
                continue;

            selection.xyz.append(space.getMinimumImage(mm_vec, center));
            selection.charges_unscaled.append(charges[i]);
            selection.charges.append(charges[i] * switching_function(min_dist));
            selection.idxs.append(i);
            selection.dists.append(min_dist);
            selection.nearest_qm_vecs.append(nearest_qm_vec);
            selection.nearest_qm_idxs.append(nearest_qm_idx);
        }

        return selection;
    }

    // Add the switching function forces on each selected MM atom, with the opposite force on
    // its nearest QM atom. 'scale' converts dE/dq * q * ds/dr to kJ/mol/nm.
    inline void addQMSwitchingForces(const QMSelection &selection,
                                     const std::function<double(int)> &dE_dq,
                                     const std::function<double(double)> &switch_deriv,
                                     const SireVol::Space &space,
                                     double scale,
                                     double lambda,
                                     const QVector<int> &link_qm1_idxs,
                                     const QVector<int> &link_mm1_idxs,
                                     const QVector<double> &link_scales,
                                     std::vector<OpenMM::Vec3> &forces)
    {
        using SireMaths::Vector;

        for (int i = 0; i < selection.idxs.size(); ++i)
        {
            const double dsdr = switch_deriv(selection.dists[i]);
            const double total = dE_dq(i) * selection.charges_unscaled[i];
            if (dsdr == 0.0 or total == 0.0)
                continue;

            const auto &qm = selection.nearest_qm_vecs[i];
            const Vector r_hat = (space.getMinimumImage(selection.xyz[i], qm) - qm).normalise();
            const double magnitude = -scale * total * dsdr;
            const OpenMM::Vec3 f(magnitude * r_hat[0], magnitude * r_hat[1], magnitude * r_hat[2]);

            forces[selection.idxs[i]] += lambda * f;

            const int nearest = selection.nearest_qm_idxs[i];
            if (nearest >= 0)
            {
                forces[nearest] -= lambda * f;
            }
            else
            {
                const int k = -nearest - 1;
                const double gk = link_scales[k];
                forces[link_qm1_idxs[k]] -= lambda * (1.0 - gk) * f;
                forces[link_mm1_idxs[k]] -= lambda * gk * f;
            }
        }
    }

    // OpenMM's Coulomb constant, in kJ/mol Angstrom / e^2.
    static const double QM_COULOMB_CONSTANT = 1389.3545764438198;

    inline void checkQMCoulombScales(const QVector<int> &qm_atoms,
                                     const QVector<int> &mm_atoms,
                                     const QVector<double> &scales)
    {
        if (qm_atoms.count() != mm_atoms.count() or qm_atoms.count() != scales.count())
            throw SireError::incompatible_error(QObject::tr(
                                                    "The numbers of QM atoms (%1), MM atoms (%2) and Coulomb "
                                                    "scale factors (%3) must match.")
                                                    .arg(qm_atoms.count())
                                                    .arg(mm_atoms.count())
                                                    .arg(scales.count()),
                                                CODELOC);
    }

    // The key of a QM-MM atom pair in a table of Coulomb scale factors.
    inline qint64 qmPairKey(int qm_idx, int mm_idx)
    {
        return (qint64(qm_idx) << 32) | quint32(mm_idx);
    }

    // The Coulomb energy (kJ/mol) between the MM charges of the QM atoms and the given MM
    // charges, with the pairs scaled and the reaction field applied as in the MM force.
    // Adds lambda times the negative of its forces, since the embedding replaces it, and
    // returns dE/dq (kJ/mol/e) of each MM charge in 'dE_dq'.
    inline double subtractQMCoulomb(const QVector<int> &qm_idxs,
                                    const QVector<SireMaths::Vector> &qm_vecs,
                                    const QVector<double> &charges,
                                    const QVector<int> &mm_idxs,
                                    const QVector<SireMaths::Vector> &mm_vecs,
                                    const QVector<double> &mm_charges,
                                    const QHash<qint64, double> &scales,
                                    const QMReactionField &rf,
                                    double lambda,
                                    std::vector<OpenMM::Vec3> &forces,
                                    QVector<double> &dE_dq)
    {
        using SireMaths::Vector;

        double energy = 0.0;
        dE_dq = QVector<double>(mm_idxs.size(), 0.0);

        for (int i = 0; i < qm_idxs.size(); ++i)
        {
            const double q_qm = charges[qm_idxs[i]];
            if (q_qm == 0.0)
                continue;

            for (int j = 0; j < mm_idxs.size(); ++j)
            {
                const auto scale_it = scales.constFind(qmPairKey(qm_idxs[i], mm_idxs[j]));
                const bool is_exception = scale_it != scales.constEnd();
                const double scale = is_exception ? scale_it.value() : 1.0;
                if (scale == 0.0)
                    continue;

                const Vector delta = qm_vecs[i] - mm_vecs[j];
                const double r = delta.length();

                // Exceptions are plain Coulomb, and other pairs use the reaction field.
                double g = 1.0 / r;
                double dg = 1.0 / (r * r * r);

                if (rf.cutoff > 0.0 and not is_exception)
                {
                    if (r >= rf.cutoff)
                        continue;

                    g += rf.k * r * r - rf.c;
                    dg -= 2.0 * rf.k;
                }

                const double phi = QM_COULOMB_CONSTANT * scale * q_qm * g;

                energy += phi * mm_charges[j];
                dE_dq[j] += phi;

                // The force on the QM atom is -dE/dr_qm, converted to kJ/mol/nm.
                const Vector f = (10.0 * QM_COULOMB_CONSTANT * scale * q_qm * mm_charges[j] * dg) * delta;
                const OpenMM::Vec3 omm_f(f[0], f[1], f[2]);

                forces[qm_idxs[i]] -= lambda * omm_f;
                forces[mm_idxs[j]] += lambda * omm_f;
            }
        }

        return energy;
    }
}

#endif
