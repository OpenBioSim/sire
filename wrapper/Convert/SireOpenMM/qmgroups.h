#ifndef SIREOPENMM_QMGROUPS_H
#define SIREOPENMM_QMGROUPS_H

#include "SireMaths/vector.h"
#include "SireVol/space.h"

#include "openmm/Vec3.h"

#include <QHash>
#include <QSet>
#include <QVector>

#include <algorithm>
#include <functional>
#include <limits>
#include <vector>

namespace SireOpenMM
{
    // The MM atoms within the QM/MM cutoff, selected and switched by group (residue),
    // so that neutral groups such as water molecules remain neutral.
    struct QMGroupSelection
    {
        // Per accepted MM atom, in group order.
        QVector<SireMaths::Vector> xyz;
        QVector<double> charges;
        QVector<double> charges_unscaled;
        QVector<int> idxs;
        QVector<int> group_slots;

        // Per accepted group.
        QVector<double> dists;
        QVector<SireMaths::Vector> centroids;
        QVector<SireMaths::Vector> nearest_qm_vecs;
        QVector<int> nearest_qm_idxs;
        QVector<int> sizes;
    };

    /** Select the groups of the 'candidates' MM atoms whose centroids (Angstrom) are
        within 'cutoff' of the nearest QM atom, imaging each atom about 'center' and
        scaling its charge by the switching function at its group's distance. Atoms
        with no group, i.e. an empty 'groups', form their own groups. If 'neighbour_list'
        is not null, it is filled with the atoms of groups within 'neighbour_list_cutoff'. */
    inline QMGroupSelection selectQMGroups(const std::vector<OpenMM::Vec3> &positions,
                                           const QVector<int> &candidates,
                                           const QVector<double> &charges,
                                           const QVector<int> &groups,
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

        // The imaged positions of each group's atoms, in candidate order.
        QHash<int, int> group_index;
        QVector<QVector<int>> members;
        QVector<QVector<Vector>> member_xyz;

        for (const auto i : candidates)
        {
            const int group = groups.isEmpty() ? -(i + 1) : groups[i];

            auto it = group_index.constFind(group);
            int slot;
            if (it == group_index.constEnd())
            {
                slot = members.size();
                group_index.insert(group, slot);
                members.append(QVector<int>());
                member_xyz.append(QVector<Vector>());
            }
            else
                slot = it.value();

            const Vector mm_vec(10 * positions[i][0], 10 * positions[i][1], 10 * positions[i][2]);
            members[slot].append(i);
            member_xyz[slot].append(space.getMinimumImage(mm_vec, center));
        }

        QMGroupSelection selection;

        for (int g = 0; g < members.size(); ++g)
        {
            Vector centroid;
            for (const auto &v : member_xyz[g])
                centroid += v;
            centroid /= member_xyz[g].size();

            double min_dist = std::numeric_limits<double>::max();
            Vector nearest_qm_vec;
            int nearest_qm_idx = -1;

            for (int j = 0; j < qm_vecs.size(); ++j)
            {
                const auto dist = space.calcDist(centroid, qm_vecs[j]);
                if (dist < min_dist)
                {
                    min_dist = dist;
                    nearest_qm_vec = qm_vecs[j];
                    nearest_qm_idx = qm_idxs[j];
                }
            }

            if (neighbour_list and min_dist < neighbour_list_cutoff)
            {
                for (const auto i : members[g])
                    neighbour_list->insert(i);
            }

            if (min_dist >= cutoff)
                continue;

            const int slot = selection.dists.size();
            const double s = switching_function(min_dist);

            selection.dists.append(min_dist);
            selection.centroids.append(centroid);
            selection.nearest_qm_vecs.append(nearest_qm_vec);
            selection.nearest_qm_idxs.append(nearest_qm_idx);
            selection.sizes.append(members[g].size());

            for (int k = 0; k < members[g].size(); ++k)
            {
                const int i = members[g][k];
                selection.xyz.append(member_xyz[g][k]);
                selection.charges_unscaled.append(charges[i]);
                selection.charges.append(charges[i] * s);
                selection.idxs.append(i);
                selection.group_slots.append(slot);
            }
        }

        return selection;
    }

    /** Add the forces from the positional dependence of the switching function. Each
        group's charges depend on the distance of its centroid from the nearest QM atom,
        so the force is shared equally by the group's atoms, with an equal and opposite
        force on the nearest QM atom, or split between QM1 and MM1 for a link atom.
        'dE_dq(i)' is the derivative of the energy with respect to the switched charge
        of accepted atom i, and 'scale' converts dE/dq * q * ds/dr to kJ/mol/nm. */
    inline void addQMGroupSwitchingForces(const QMGroupSelection &selection,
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

        QVector<double> totals(selection.dists.size(), 0.0);
        for (int i = 0; i < selection.idxs.size(); ++i)
            totals[selection.group_slots[i]] += dE_dq(i) * selection.charges_unscaled[i];

        QVector<OpenMM::Vec3> group_forces(selection.dists.size());

        for (int g = 0; g < selection.dists.size(); ++g)
        {
            const double dsdr = switch_deriv(selection.dists[g]);
            if (dsdr == 0.0 or totals[g] == 0.0)
                continue;

            const auto &qm = selection.nearest_qm_vecs[g];
            const Vector r_hat = (space.getMinimumImage(selection.centroids[g], qm) - qm).normalise();
            const double magnitude = -scale * totals[g] * dsdr;
            const OpenMM::Vec3 f(magnitude * r_hat[0], magnitude * r_hat[1], magnitude * r_hat[2]);

            group_forces[g] = f / selection.sizes[g];

            const int nearest = selection.nearest_qm_idxs[g];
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

        for (int i = 0; i < selection.idxs.size(); ++i)
            forces[selection.idxs[i]] += lambda * group_forces[selection.group_slots[i]];
    }
}

#endif
