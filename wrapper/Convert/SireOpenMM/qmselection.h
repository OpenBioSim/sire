#ifndef SIREOPENMM_QMSELECTION_H
#define SIREOPENMM_QMSELECTION_H

#include "SireMaths/vector.h"
#include "SireVol/space.h"

#include "openmm/Vec3.h"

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
}

#endif
