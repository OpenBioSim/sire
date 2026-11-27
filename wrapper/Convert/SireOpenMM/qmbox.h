#ifndef SIREOPENMM_QMBOX_H
#define SIREOPENMM_QMBOX_H

#include "openmm/Vec3.h"

#include "SireBase/console.h"
#include "SireMaths/vector.h"

#include <QObject>
#include <QVector>

#include <algorithm>
#include <cmath>

namespace SireOpenMM
{
    //! Warn if the box is too small for the MM atoms re-imaged about the QM
    //! centre to be at their minimum image with respect to every QM atom, i.e.
    //! if half the smallest box width is less than the cutoff plus the extent
    //! of the QM region. Box vectors are in nm, everything else in Angstrom.
    //! Returns true if a warning was issued.
    inline bool warnIfQMBoxTooSmall(const OpenMM::Vec3 &box_x,
                                    const OpenMM::Vec3 &box_y,
                                    const OpenMM::Vec3 &box_z,
                                    const QVector<SireMaths::Vector> &xyz_qm,
                                    const SireMaths::Vector &center,
                                    double cutoff)
    {
        using SireMaths::Vector;

        const Vector a(10 * box_x[0], 10 * box_x[1], 10 * box_x[2]);
        const Vector b(10 * box_y[0], 10 * box_y[1], 10 * box_y[2]);
        const Vector c(10 * box_z[0], 10 * box_z[1], 10 * box_z[2]);

        const double volume = std::abs(Vector::dot(a, Vector::cross(b, c)));
        const double max_area = std::max({Vector::cross(b, c).length(),
                                          Vector::cross(c, a).length(),
                                          Vector::cross(a, b).length()});
        const double half_width = 0.5 * volume / max_area;

        double extent = 0.0;
        for (const auto &qm_vec : xyz_qm)
            extent = std::max(extent, (qm_vec - center).length());

        if (half_width >= cutoff + extent)
            return false;

        SireBase::Console::warning(QObject::tr(
                                       "The periodic box is too small for the QM/MM cutoff: half the smallest "
                                       "box width (%1 A) is less than the cutoff (%2 A) plus the extent of the "
                                       "QM region from its centre (%3 A). Some MM atoms within the cutoff are "
                                       "passed to the QM engine at the wrong periodic image, which can cause "
                                       "jumps in the energy. Use a larger box or a smaller cutoff. This warning "
                                       "is only shown once.")
                                       .arg(half_width, 0, 'f', 2)
                                       .arg(cutoff, 0, 'f', 2)
                                       .arg(extent, 0, 'f', 2));

        return true;
    }
}

#endif
