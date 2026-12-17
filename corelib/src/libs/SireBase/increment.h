/********************************************\
  *
  *  Sire - Molecular Simulation Framework
  *
  *  Copyright (C) 2006  Christopher Woods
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
  *  You can contact the authors at https://sire.openbiosim.org
  *
\*********************************************/

#ifndef SIREBASE_INCREMENT_H
#define SIREBASE_INCREMENT_H

#include <QRegularExpression>
#include <QString>

SIRE_BEGIN_HEADER

namespace SireBase
{

    QString increment(QString name);

#ifndef SIRE_SKIP_INLINE_FUNCTIONS

    /** A small function that increments a name, e.g. the name foobar_1 will be incremented
        to foobar_2, or foobar will be incremented to foobar_1 */
    SIRE_ALWAYS_INLINE QString increment(QString name)
    {
        const QRegularExpression nummatch("_(\\d+)$");

        const auto match = nummatch.match(name);
        if (match.hasMatch())
        {
            int pos = match.capturedStart(0);
            QString numstring = match.captured(1);
            int lgth = numstring.size();
            int num = numstring.toInt();
            name.remove(pos, name.length());
            num++;
            return QString("%1_%2").arg(name).arg(QString::number(num), lgth, '0');
        }
        else
            return QString("%1_1").arg(name);
    }

#endif // SIRE_SKIP_INLINE_FUNCTIONS

} // namespace SireBase

SIRE_EXPOSE_FUNCTION(SireBase::increment);

SIRE_END_HEADER

#endif
