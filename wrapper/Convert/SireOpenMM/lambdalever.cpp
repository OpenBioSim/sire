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

#include "lambdalever.h"
#include "pyqm.h"

#include "SireBase/arrayproperty.hpp"
#include "SireBase/propertymap.h"

#include "SireCAS/values.h"

#include "tostring.h"

#ifdef SIRE_USE_CUPOTENTIAL
#include "nvopenmm/NonbondedForce.h"
#endif

using namespace SireOpenMM;
using namespace SireCAS;
using namespace SireBase;

#ifdef SIRE_USE_CUPOTENTIAL
#define CLJ_CALL(call) (nv != nullptr ? nv->call : stock->call)
#else
#define CLJ_CALL(call) (stock->call)
#endif

namespace
{
    /** Forwards the parameter API used by the lever to the "clj" force, which is
     *  either an OpenMM::NonbondedForce or a cuPotential NvOpenMM::NonbondedForce. */
    class CLJForce
    {
    public:
        explicit CLJForce(OpenMM::Force &force)
        {
            stock = dynamic_cast<OpenMM::NonbondedForce *>(&force);
#ifdef SIRE_USE_CUPOTENTIAL
            if (stock == nullptr)
                nv = dynamic_cast<NvOpenMM::NonbondedForce *>(&force);
            if (stock == nullptr and nv == nullptr)
#else
            if (stock == nullptr)
#endif
                throw SireError::invalid_cast(QObject::tr(
                                                  "Cannot cast the force called 'clj' to a NonbondedForce. "
                                                  "We think it is a %1.")
                                                  .arg(QString::fromStdString(force.getName())),
                                              CODELOC);
        }

        int getNumParticles() const
        {
            return CLJ_CALL(getNumParticles());
        }

        double getCutoffDistance() const
        {
            return CLJ_CALL(getCutoffDistance());
        }

        void getParticleParameters(int i, double &q, double &sig, double &eps) const
        {
            CLJ_CALL(getParticleParameters(i, q, sig, eps));
        }

        void setParticleParameters(int i, double q, double sig, double eps)
        {
            CLJ_CALL(setParticleParameters(i, q, sig, eps));
        }

        void getExceptionParameters(int i, int &a0, int &a1, double &qq, double &sig, double &eps) const
        {
            CLJ_CALL(getExceptionParameters(i, a0, a1, qq, sig, eps));
        }

        void setExceptionParameters(int i, int a0, int a1, double qq, double sig, double eps)
        {
            CLJ_CALL(setExceptionParameters(i, a0, a1, qq, sig, eps));
        }

        void updateParametersInContext(OpenMM::Context &context)
        {
            CLJ_CALL(updateParametersInContext(context));
        }

    private:
        OpenMM::NonbondedForce *stock = nullptr;
#ifdef SIRE_USE_CUPOTENTIAL
        NvOpenMM::NonbondedForce *nv = nullptr;
#endif
    };
}

#undef CLJ_CALL

//////
////// Implementation of MolLambdaCache
//////

MolLambdaCache::MolLambdaCache() : lam_val(0)
{
}

MolLambdaCache::MolLambdaCache(double lam)
    : lam_val(lam)
{
}

MolLambdaCache::MolLambdaCache(double lam, const MolLambdaCache &prev)
    : lam_val(lam)
{
    QReadLocker lkr(&(const_cast<MolLambdaCache *>(&prev)->lock));
    prev_cache = prev.cache;
}

MolLambdaCache::MolLambdaCache(const MolLambdaCache &other)
    : lam_val(other.lam_val), cache(other.cache), prev_cache(other.prev_cache)
{
}

MolLambdaCache::~MolLambdaCache()
{
}

MolLambdaCache &MolLambdaCache::operator=(const MolLambdaCache &other)
{
    if (this != &other)
    {
        lam_val = other.lam_val;
        cache = other.cache;
        prev_cache = other.prev_cache;
    }

    return *this;
}

bool MolLambdaCache::hasChanged(const QString &force, const QString &key) const
{
    return this->hasChanged(force, key, QString());
}

bool MolLambdaCache::hasChanged(const QString &force, const QString &key,
                                const QString &subkey) const
{
    if (prev_cache.isEmpty())
        return true;

    QString cache_key = key;

    if (not subkey.isEmpty())
        cache_key += ("::" + subkey);

    const QString force_key = force + "::" + cache_key;

    const auto prev_it = prev_cache.constFind(force_key);
    if (prev_it == prev_cache.constEnd())
        return true;

    auto nonconst_this = const_cast<MolLambdaCache *>(this);
    QReadLocker lkr(&(nonconst_this->lock));

    const auto curr_it = cache.constFind(force_key);
    if (curr_it == cache.constEnd())
        return true;

    return curr_it.value() != prev_it.value();
}

const QVector<double> &MolLambdaCache::morph(const LambdaSchedule &schedule,
                                             const QString &force,
                                             const QString &key,
                                             const QString &subkey,
                                             const QVector<double> &initial,
                                             const QVector<double> &final) const
{
    auto nonconst_this = const_cast<MolLambdaCache *>(this);

    QString cache_key = key;

    if (not subkey.isEmpty())
        cache_key += ("::" + subkey);

    QString force_key = force + "::" + cache_key;

    QReadLocker lkr(&(nonconst_this->lock));

    auto it = cache.constFind(force_key);

    if (it != cache.constEnd())
        return it.value();

    lkr.unlock();

    QWriteLocker wkr(&(nonconst_this->lock));

    // check that someone didn't beat us to create the values
    it = cache.constFind(force_key);

    if (it != cache.constEnd())
        return it.value();

    const auto stage = schedule.getStage(lam_val);

    if (schedule.hasForceSpecificEquation(stage, force, key))
    {
        // create the values specific for this lever for this force
        nonconst_this->cache.insert(force_key,
                                    schedule.morph(force, key,
                                                   initial, final, lam_val));
    }
    else
    {
        // all forces use the same equation for this lever
        // Look for the common equation
        it = cache.constFind(cache_key);

        if (it == cache.constEnd())
        {
            // we're the first - create the values and cache them
            nonconst_this->cache.insert(cache_key,
                                        schedule.morph("*", key,
                                                       initial, final, lam_val));

            it = cache.constFind(cache_key);
        }

        // save this equation for this force for this lever
        nonconst_this->cache.insert(force_key, it.value());
    }

    return cache.constFind(force_key).value();
}

const QVector<double> &MolLambdaCache::morph(const LambdaSchedule &schedule,
                                             const QString &force,
                                             const QString &key,
                                             const QVector<double> &initial,
                                             const QVector<double> &final) const
{
    return this->morph(schedule, force, key, QString(), initial, final);
}

//////
////// Implementation of LeverCache
//////

LeverCache::LeverCache()
{
}

LeverCache::LeverCache(const LeverCache &other)
    : cache(other.cache), prev_lam_vals(other.prev_lam_vals)
{
}

LeverCache::~LeverCache()
{
}

LeverCache &LeverCache::operator=(const LeverCache &other)
{
    if (this != &other)
    {
        cache = other.cache;
        prev_lam_vals = other.prev_lam_vals;
    }

    return *this;
}

const MolLambdaCache &LeverCache::get(int molidx, double lam_val) const
{
    auto nonconst_this = const_cast<LeverCache *>(this);

    if (not this->cache.contains(molidx))
    {
        nonconst_this->cache.insert(molidx, QHash<double, MolLambdaCache>());
    }

    auto &mol_cache = nonconst_this->cache.find(molidx).value();

    auto it = mol_cache.constFind(lam_val);

    if (it == mol_cache.constEnd())
    {
        // Create a new cache for this lambda value, initialising prev_cache
        // from the previous lambda's computed values so hasChanged() works.
        auto prev_it = nonconst_this->prev_lam_vals.constFind(molidx);
        if (prev_it != nonconst_this->prev_lam_vals.constEnd())
        {
            auto old_it = mol_cache.constFind(prev_it.value());
            if (old_it != mol_cache.constEnd())
                it = mol_cache.insert(lam_val, MolLambdaCache(lam_val, old_it.value()));
            else
                it = mol_cache.insert(lam_val, MolLambdaCache(lam_val));
        }
        else
        {
            it = mol_cache.insert(lam_val, MolLambdaCache(lam_val));
        }
    }

    nonconst_this->prev_lam_vals[molidx] = lam_val;

    return it.value();
}

void LeverCache::clear()
{
    cache.clear();
}

//////
////// Implementation of LambdaLever
//////

LambdaLever::LambdaLever()
    : SireBase::ConcreteProperty<LambdaLever, SireBase::Property>(),
      last_rest2_scale(-1.0),
      last_qmff_lam(-1.0),
      last_qmff_embed_lam(-1.0)
{
}

LambdaLever::LambdaLever(const LambdaLever &other)
    : SireBase::ConcreteProperty<LambdaLever, SireBase::Property>(other),
      name_to_ffidx(other.name_to_ffidx),
      name_to_restraintidx(other.name_to_restraintidx),
      name_to_groupidx(other.name_to_groupidx),
      lambda_schedule(other.lambda_schedule),
      perturbable_mols(other.perturbable_mols),
      start_indices(other.start_indices),
      perturbable_maps(other.perturbable_maps),
      lambda_cache(other.lambda_cache),
      last_rest2_scale(-1.0),
      last_qmff_lam(-1.0),
      last_qmff_embed_lam(-1.0),
      qm_exception_idxs(other.qm_exception_idxs)
{
}

LambdaLever::~LambdaLever()
{
}

LambdaLever &LambdaLever::operator=(const LambdaLever &other)
{
    if (this != &other)
    {
        name_to_ffidx = other.name_to_ffidx;
        name_to_restraintidx = other.name_to_restraintidx;
        name_to_groupidx = other.name_to_groupidx;
        lambda_schedule = other.lambda_schedule;
        perturbable_mols = other.perturbable_mols;
        start_indices = other.start_indices;
        perturbable_maps = other.perturbable_maps;
        lambda_cache = other.lambda_cache;
        qm_exception_idxs = other.qm_exception_idxs;
        Property::operator=(other);
    }

    return *this;
}

bool LambdaLever::operator==(const LambdaLever &other) const
{
    return name_to_ffidx == other.name_to_ffidx and
           name_to_restraintidx == other.name_to_restraintidx and
           lambda_schedule == other.lambda_schedule and
           perturbable_mols == other.perturbable_mols and
           start_indices == other.start_indices and
           perturbable_maps == other.perturbable_maps and
           qm_exception_idxs == other.qm_exception_idxs;
}

bool LambdaLever::operator!=(const LambdaLever &other) const
{
    return not this->operator==(other);
}

LambdaLever *LambdaLever::clone() const
{
    return new LambdaLever(*this);
}

const char *LambdaLever::what() const
{
    return LambdaLever::typeName();
}

const char *LambdaLever::typeName()
{
    return QMetaType::typeName(qMetaTypeId<LambdaLever>());
}

bool LambdaLever::hasLever(const QString &lever_name)
{
    return this->lambda_schedule.getLevers().contains(lever_name);
}

void LambdaLever::addLever(const QString &lever_name)
{
    this->lambda_schedule.addLever(lever_name);
    this->lambda_cache.clear();
}

/** Get the index of the force called 'name'. Returns -1 if
 *  there is no force with this name
 */
int LambdaLever::getForceIndex(const QString &name) const
{
    auto it = name_to_ffidx.constFind(name);

    if (it == name_to_ffidx.constEnd())
    {
        return -1;
    }

    return it.value();
}

/** Get the C++ type of the force called 'name'. Returns an
 *  empty string if there is no such force
 */
QString LambdaLever::getForceType(const QString &name,
                                  const OpenMM::System &system) const
{
    int idx = this->getForceIndex(name);

    if (idx == -1)
        return QString();

    if (idx < 0 or idx >= system.getNumForces())
    {
        throw SireError::invalid_key(QObject::tr(
                                         "The index for the Force called '%1', %2, is invalid for an "
                                         "OpenMM System which has %3 forces.")
                                         .arg(name)
                                         .arg(idx)
                                         .arg(system.getNumForces()),
                                     CODELOC);
    }

    const OpenMM::Force &force = system.getForce(idx);

    return QString::fromStdString(force.getName());
}

/** Set the force group index for the force called 'name'. */
void LambdaLever::setForceGroup(const QString &name, int group_idx)
{
    name_to_groupidx.insert(name, group_idx);
}

/** Set the force group index for the restraint called 'name'.
 *  Unlike setForceGroup, this is a no-op if the name is already registered,
 *  since multiple restraint forces can share the same name and group.
 */
void LambdaLever::setRestraintForceGroup(const QString &name, int group_idx)
{
    if (!name_to_groupidx.contains(name))
        name_to_groupidx.insert(name, group_idx);
}

/** Get the force group index for the force called 'name'.
 *  Returns -1 if there is no force with this name.
 */
int LambdaLever::getForceGroup(const QString &name) const
{
    auto it = name_to_groupidx.constFind(name);

    if (it == name_to_groupidx.constEnd())
        return -1;

    return it.value();
}

/** Return the names of all forces and restraints that have been assigned
 *  a force group index.
 */
QStringList LambdaLever::getForceNames() const
{
    return name_to_groupidx.keys();
}

/** Return whether the named force had parameters changed in the last
 *  setLambda call. Returns false if the name is not recognised.
 */
bool LambdaLever::wasForceChanged(const QString &name) const
{
    auto it = last_changed_forces.constFind(name);

    if (it == last_changed_forces.constEnd())
        return false;

    return it.value();
}

void LambdaLever::setGCMCWaterAtoms(const QVector<int> &atoms)
{
    gcmc_water_atoms = QSet<int>(atoms.begin(), atoms.end());
}

boost::tuple<int, int, double, double, double, double, double>
get_exception(int atom0, int atom1, int start_index,
              double coul_14_scl, double lj_14_scl,
              const QVector<double> &morphed_charges,
              const QVector<double> &morphed_sigmas,
              const QVector<double> &morphed_epsilons,
              const QVector<double> &morphed_alphas,
              const QVector<double> &morphed_kappas)
{
    double charge = 0.0;
    double sigma = 0.0;
    double epsilon = 0.0;
    double alpha = 0.0;
    double kappa = 0.0;

    if (coul_14_scl != 0 or lj_14_scl != 0)
    {
        const int n = morphed_charges.count();

        if (morphed_sigmas.count() != n or morphed_epsilons.count() != n)
        {
            throw SireError::program_bug(QObject::tr(
                                             "Expect same number of parameters! %1 vs %2 vs %3")
                                             .arg(n)
                                             .arg(morphed_sigmas.count())
                                             .arg(morphed_epsilons.count()),
                                         CODELOC);
        }

        if (atom0 < 0 or atom0 >= n or atom1 < 0 or atom1 >= n)
        {
            throw SireError::invalid_index(QObject::tr(
                                               "Wrong number of parameters (%1) for these atoms (%2, %3)")
                                               .arg(n)
                                               .arg(atom0)
                                               .arg(atom1),
                                           CODELOC);
        }

        charge = coul_14_scl * morphed_charges.constData()[atom0] * morphed_charges.constData()[atom1];
        sigma = 0.5 * (morphed_sigmas.constData()[atom0] + morphed_sigmas.constData()[atom1]);
        epsilon = lj_14_scl * std::sqrt(morphed_epsilons.constData()[atom0] * morphed_epsilons.constData()[atom1]);

        if (not morphed_alphas.isEmpty())
        {
            alpha = std::max(morphed_alphas[atom0], morphed_alphas[atom1]);
        }

        // clamp alpha between 0 and 1
        if (alpha < 0)
            alpha = 0;
        else if (alpha > 1)
            alpha = 1;

        if (not morphed_kappas.isEmpty())
        {
            kappa = std::max(morphed_kappas[atom0], morphed_kappas[atom1]);
        }

        // clamp kappa between 0 and 1
        if (kappa < 0)
            kappa = 0;
        else if (kappa > 1)
            kappa = 1;
    }

    if (charge == 0 and epsilon == 0)
    {
        // openmm tries to optimise away zero parameters - this is an issue
        // as perturbation requires that we don't remove them!
        // If we don't do this, then we get a
        // "updateParametersInContext: The set of non-excluded exceptions has changed"
        /// exception when we update parameters in context
        sigma = 1e-9;
        epsilon = 1e-9;
    }

    return boost::make_tuple(atom0 + start_index,
                             atom1 + start_index,
                             charge, sigma, epsilon,
                             alpha, kappa);
}

/** Get all of the lever values that would be set for the passed
 *  lambda values using the current context. This returns a PropertyList
 *  of columns, where each column is a PropertyMap with the column name
 *  and either double or QString array property of values.
 *
 *  This is designed to be used by a higher-level python function that
 *  will convert this output into, e.g. a pandas DataFrame
 */
PropertyList LambdaLever::getLeverValues(const QVector<double> &lambda_values,
                                         const PerturbableOpenMMMolecule &mol) const
{
    if (lambda_values.isEmpty() or this->lambda_schedule.isNull() or mol.isNull())
        return PropertyList();

    PropertyList ret;

    const auto &schedule = this->lambda_schedule.getMoleculeSchedule(0);

    QVector<QString> column_names;

    column_names.append("lambda");

    QVector<double> lamvals;
    QVector<QVector<double>> lever_values;

    bool is_first = true;

    for (auto lambda_value : lambda_values)
    {
        int idx = 0;

        lambda_value = this->lambda_schedule.clamp(lambda_value);

        lamvals.append(lambda_value);

        const auto &cache = this->lambda_cache.get(0, lambda_value);

        QVector<double> vals;

        const auto morphed_charges = cache.morph(
            schedule,
            "clj", "charge",
            mol.getCharges0(),
            mol.getCharges1());

        vals += morphed_charges;

        if (is_first)
        {
            for (int i = 0; i < morphed_charges.count(); ++i)
            {
                column_names.append(QString("clj-charge-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : vals)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_sigmas = cache.morph(
            schedule,
            "clj", "sigma",
            mol.getSigmas0(),
            mol.getSigmas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_sigmas.count(); ++i)
            {
                column_names.append(QString("clj-sigma-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_sigmas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_epsilons = cache.morph(
            schedule,
            "clj", "epsilon",
            mol.getEpsilons0(),
            mol.getEpsilons1());

        if (is_first)
        {
            for (int i = 0; i < morphed_epsilons.count(); ++i)
            {
                column_names.append(QString("clj-epsilon-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_epsilons)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_alphas = cache.morph(
            schedule,
            "clj", "alpha",
            mol.getAlphas0(),
            mol.getAlphas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_alphas.count(); ++i)
            {
                column_names.append(QString("clj-alpha-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_alphas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_kappas = cache.morph(
            schedule,
            "clj", "kappa",
            mol.getKappas0(),
            mol.getKappas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_kappas.count(); ++i)
            {
                column_names.append(QString("clj-kappa-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_kappas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_charge_scale = cache.morph(
            schedule,
            "clj", "charge_scale",
            mol.getChargeScales0(),
            mol.getChargeScales1());

        if (is_first)
        {
            for (int i = 0; i < morphed_charge_scale.count(); ++i)
            {
                column_names.append(QString("clj-charge_scale-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_charge_scale)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_lj_scale = cache.morph(
            schedule,
            "clj", "lj_scale",
            mol.getLJScales0(),
            mol.getLJScales1());

        if (is_first)
        {
            for (int i = 0; i < morphed_lj_scale.count(); ++i)
            {
                column_names.append(QString("clj-lj_scale-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_lj_scale)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost_charges = cache.morph(
            schedule,
            "ghost/ghost", "charge",
            mol.getCharges0(),
            mol.getCharges1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost_charges.count(); ++i)
            {
                column_names.append(QString("ghost/ghost-charge-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost_charges)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost_sigmas = cache.morph(
            schedule,
            "ghost/ghost", "sigma",
            mol.getSigmas0(),
            mol.getSigmas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost_sigmas.count(); ++i)
            {
                column_names.append(QString("ghost/ghost-sigma-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost_sigmas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost_epsilons = cache.morph(
            schedule,
            "ghost/ghost", "epsilon",
            mol.getEpsilons0(),
            mol.getEpsilons1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost_epsilons.count(); ++i)
            {
                column_names.append(QString("ghost/ghost-epsilon-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost_epsilons)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost_alphas = cache.morph(
            schedule,
            "ghost/ghost", "alpha",
            mol.getAlphas0(),
            mol.getAlphas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost_alphas.count(); ++i)
            {
                column_names.append(QString("ghost/ghost-alpha-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost_alphas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost_kappas = cache.morph(
            schedule,
            "ghost/ghost", "kappa",
            mol.getKappas0(),
            mol.getKappas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost_kappas.count(); ++i)
            {
                column_names.append(QString("ghost/ghost-kappa-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost_kappas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_nonghost_charges = cache.morph(
            schedule,
            "ghost/non-ghost", "charge",
            mol.getCharges0(),
            mol.getCharges1());

        if (is_first)
        {
            for (int i = 0; i < morphed_nonghost_charges.count(); ++i)
            {
                column_names.append(QString("ghost/non-ghost-charge-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_nonghost_charges)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_nonghost_sigmas = cache.morph(
            schedule,
            "ghost/non-ghost", "sigma",
            mol.getSigmas0(),
            mol.getSigmas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_nonghost_sigmas.count(); ++i)
            {
                column_names.append(QString("ghost/non-ghost-sigma-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_nonghost_sigmas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_nonghost_epsilons = cache.morph(
            schedule,
            "ghost/non-ghost", "epsilon",
            mol.getEpsilons0(),
            mol.getEpsilons1());

        if (is_first)
        {
            for (int i = 0; i < morphed_nonghost_epsilons.count(); ++i)
            {
                column_names.append(QString("ghost/non-ghost-epsilon-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_nonghost_epsilons)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_nonghost_alphas = cache.morph(
            schedule,
            "ghost/non-ghost", "alpha",
            mol.getAlphas0(),
            mol.getAlphas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_nonghost_alphas.count(); ++i)
            {
                column_names.append(QString("ghost/non-ghost-alpha-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_nonghost_alphas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_nonghost_kappas = cache.morph(
            schedule,
            "ghost/non-ghost", "kappa",
            mol.getKappas0(),
            mol.getKappas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_nonghost_kappas.count(); ++i)
            {
                column_names.append(QString("ghost/non-ghost-kappa-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_nonghost_kappas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_charges = cache.morph(
            schedule,
            "ghost-14", "charge",
            mol.getCharges0(),
            mol.getCharges1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_charges.count(); ++i)
            {
                column_names.append(QString("ghost-14-charge-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_charges)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_sigmas = cache.morph(
            schedule,
            "ghost-14", "sigma",
            mol.getSigmas0(),
            mol.getSigmas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_sigmas.count(); ++i)
            {
                column_names.append(QString("ghost-14-sigma-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_sigmas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_epsilons = cache.morph(
            schedule,
            "ghost-14", "epsilon",
            mol.getEpsilons0(),
            mol.getEpsilons1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_epsilons.count(); ++i)
            {
                column_names.append(QString("ghost-14-epsilon-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_epsilons)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_alphas = cache.morph(
            schedule,
            "ghost-14", "alpha",
            mol.getAlphas0(),
            mol.getAlphas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_alphas.count(); ++i)
            {
                column_names.append(QString("ghost-14-alpha-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_alphas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_kappas = cache.morph(
            schedule,
            "ghost-14", "kappa",
            mol.getKappas0(),
            mol.getKappas1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_kappas.count(); ++i)
            {
                column_names.append(QString("ghost-14-kappa-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_kappas)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_charge_scale = cache.morph(
            schedule,
            "ghost-14", "charge_scale",
            mol.getChargeScales0(),
            mol.getChargeScales1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_charge_scale.count(); ++i)
            {
                column_names.append(QString("ghost-14-charge_scale-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_charge_scale)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_ghost14_lj_scale = cache.morph(
            schedule,
            "ghost-14", "lj_scale",
            mol.getLJScales0(),
            mol.getLJScales1());

        if (is_first)
        {
            for (int i = 0; i < morphed_ghost14_lj_scale.count(); ++i)
            {
                column_names.append(QString("ghost-14-lj_scale-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_ghost14_lj_scale)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        auto perturbable_constraints = mol.getPerturbableConstraints();

        const auto &idxs = boost::get<0>(perturbable_constraints);
        const auto &r0_0 = boost::get<1>(perturbable_constraints);
        const auto &r0_1 = boost::get<2>(perturbable_constraints);

        if (not idxs.isEmpty())
        {
            const auto morphed_constraint_length = cache.morph(
                schedule,
                "bond", "bond_length", "constraint",
                r0_0, r0_1);

            if (is_first)
            {
                for (int i = 0; i < morphed_constraint_length.count(); ++i)
                {
                    column_names.append(QString("bond-constraint-%1").arg(i + 1));
                    lever_values.append(QVector<double>());
                }
            }

            for (const auto &val : morphed_constraint_length)
            {
                lever_values[idx].append(val);
                idx += 1;
            }
        }

        const auto morphed_bond_k = cache.morph(
            schedule,
            "bond", "bond_k",
            mol.getBondKs0(),
            mol.getBondKs1());

        if (is_first)
        {
            for (int i = 0; i < morphed_bond_k.count(); ++i)
            {
                column_names.append(QString("bond-bond_k-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_bond_k)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_bond_length = cache.morph(
            schedule,
            "bond", "bond_length",
            mol.getBondLengths0(),
            mol.getBondLengths1());

        if (is_first)
        {
            for (int i = 0; i < morphed_bond_length.count(); ++i)
            {
                column_names.append(QString("bond-bond_length-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_bond_length)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_angle_k = cache.morph(
            schedule,
            "angle", "angle_k",
            mol.getAngleKs0(),
            mol.getAngleKs1());

        if (is_first)
        {
            for (int i = 0; i < morphed_angle_k.count(); ++i)
            {
                column_names.append(QString("angle-angle_k-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_angle_k)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_angle_size = cache.morph(
            schedule,
            "angle", "angle_size",
            mol.getAngleSizes0(),
            mol.getAngleSizes1());

        if (is_first)
        {
            for (int i = 0; i < morphed_angle_size.count(); ++i)
            {
                column_names.append(QString("angle-angle_size-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_angle_size)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_torsion_phase = cache.morph(
            schedule,
            "torsion", "torsion_phase",
            mol.getTorsionPhases0(),
            mol.getTorsionPhases1());

        if (is_first)
        {
            for (int i = 0; i < morphed_torsion_phase.count(); ++i)
            {
                column_names.append(QString("torsion-torsion_phase-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_torsion_phase)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_torsion_k = cache.morph(
            schedule,
            "torsion", "torsion_k",
            mol.getTorsionKs0(),
            mol.getTorsionKs1());

        if (is_first)
        {
            for (int i = 0; i < morphed_torsion_k.count(); ++i)
            {
                column_names.append(QString("torsion-torsion_k-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_torsion_k)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        const auto morphed_cmap_grid = cache.morph(
            schedule,
            "cmap", "cmap_grid",
            mol.getCMAPGrids0(),
            mol.getCMAPGrids1());

        if (is_first)
        {
            for (int i = 0; i < morphed_cmap_grid.count(); ++i)
            {
                column_names.append(QString("cmap-cmap_grid-%1").arg(i + 1));
                lever_values.append(QVector<double>());
            }
        }

        for (const auto &val : morphed_cmap_grid)
        {
            lever_values[idx].append(val);
            idx += 1;
        }

        is_first = false;
    }

    ret.append(StringArrayProperty(column_names));
    ret.append(DoubleArrayProperty(lamvals));

    for (const auto &column : lever_values)
    {
        ret.append(DoubleArrayProperty(column));
    }

    return ret;
}

/** Set the value of lambda in the passed context. Returns the
 *  actual value of lambda set.
 */
double LambdaLever::setLambda(OpenMM::Context &context,
                              double lambda_value,
                              double rest2_scale,
                              bool update_constraints) const
{
    // go over each forcefield and update the parameters in the forcefield,
    // and then pass those updated parameters to the context
    if (this->lambda_schedule.isNull())
        return 0.0;

    lambda_value = this->lambda_schedule.clamp(lambda_value);

    // This is the temperature scale factor, so we need to invert to get the energy
    // scale factor.
    rest2_scale = 1.0 / rest2_scale;

    // Detect whether REST2 scaling changed since the last setLambda call.
    // REST2 is applied on top of morphed parameters, so a change in scale
    // requires re-uploading parameters even if morphed values are unchanged.
    const bool rest2_changed = (rest2_scale != last_rest2_scale);
    last_rest2_scale = rest2_scale;

    // Store the REST charge scaling factor for non-bonded interactions.
    const auto sqrt_rest2_scale = std::sqrt(rest2_scale);

    // we need an editable reference to the system to get editable
    // pointers to the forces...
    OpenMM::System &system = const_cast<OpenMM::System &>(context.getSystem());

    // get copies of the forcefields in which the parameters will be changed
    auto qmff = this->getForce<QMForce>("qmff", system);
    std::unique_ptr<CLJForce> clj_force;
    {
        const int clj_idx = this->getForceIndex("clj");
        if (clj_idx >= 0)
            clj_force.reset(new CLJForce(system.getForce(clj_idx)));
    }
    CLJForce *cljff = clj_force.get();
    auto ghost_ghostff = this->getForce<OpenMM::CustomNonbondedForce>("ghost/ghost", system);
    auto ghost_nonghostff = this->getForce<OpenMM::CustomNonbondedForce>("ghost/non-ghost", system);
    auto ghost_14ff = this->getForce<OpenMM::CustomBondForce>("ghost-14", system);
    auto ghost_pairff = this->getForce<OpenMM::CustomBondForce>("ghost/ghost-pairs", system);
    auto ghost_pair_rff = this->getForce<OpenMM::CustomBondForce>("clj-ghost-pairs", system);
    auto ring_breaking_rff = this->getForce<OpenMM::CustomBondForce>("clj-ring-break", system);
    auto ring_making_rff = this->getForce<OpenMM::CustomBondForce>("clj-ring-make", system);
    auto exception_rff = this->getForce<OpenMM::CustomBondForce>("clj-exceptions", system);
    auto ring_breaking_ff = this->getForce<OpenMM::CustomBondForce>("ring-break", system);
    auto ring_making_ff = this->getForce<OpenMM::CustomBondForce>("ring-make", system);
    auto bondff = this->getForce<OpenMM::HarmonicBondForce>("bond", system);
    auto angff = this->getForce<OpenMM::HarmonicAngleForce>("angle", system);
    auto dihff = this->getForce<OpenMM::PeriodicTorsionForce>("torsion", system);
    auto cmapff = this->getForce<OpenMM::CMAPTorsionForce>("cmap", system);

    // we know if we have peturbable ghost atoms if we have the ghost forcefields
    const bool have_ghost_atoms = (ghost_ghostff != 0 or ghost_nonghostff != 0);

    // whether the constraints have changed
    bool have_constraints_changed = false;

    std::vector<double> custom_params = {0.0, 0.0, 0.0, 0.0, 0.0};

    // The MM charges of the embedded atoms of an end-states QM force are scaled
    // by (1 - embed), so that the embedding replaces their electrostatics.
    QSet<int> embed_atoms;
    double embed_charge_scale = 1.0;
    bool embed_charge_scale_changed = false;

    if (qmff != 0)
    {
        double lam = this->lambda_schedule.morph("qmff", "ml", 0.0, 1.0, lambda_value);
        // The embedding follows the ML energy from MM to ML. Between two ML end states the MM charges
        // are kept, so it is off unless the schedule switches it on, e.g. with add_embedding_stages.
        const double embed1 = qmff->getIsEndStates() ? 0.0 : 1.0;
        double embed_lam = this->lambda_schedule.morph("qmff", "embed", 0.0, embed1, lambda_value);

        if (qmff->getIsEndStates())
        {
            const auto atoms = qmff->getEmbedAtoms();
            embed_atoms = QSet<int>(atoms.begin(), atoms.end());
            embed_charge_scale = 1.0 - std::max(0.0, std::min(1.0, embed_lam));
            embed_charge_scale_changed = (embed_lam != last_qmff_embed_lam);
        }

        last_changed_forces["qmff"] = (lam != last_qmff_lam or embed_lam != last_qmff_embed_lam);
        qmff->setLambda(lam);
        qmff->setEmbedLambda(embed_lam);
        last_qmff_lam = lam;
        last_qmff_embed_lam = embed_lam;
    }

    // track whether parameters actually changed for each force, so we only
    // call updateParametersInContext when necessary
    bool has_changed_cljff = false;
    bool has_changed_ghostff = false;
    bool has_changed_ghost14ff = false;
    bool has_changed_ring_breaking_ff = false;
    bool has_changed_ring_making_ff = false;
    bool has_changed_bondff = false;
    bool has_changed_angff = false;
    bool has_changed_dihff = false;
    bool has_changed_cmap = false;

    // Pre-compute ring-break/make alpha and coul_kappa values so the per-mol
    // exception update loop and the later global-parameter block both use the
    // same values.
    const double rb_alpha = (ring_breaking_ff != nullptr)
                                ? std::max(0.0, std::min(1.0, this->lambda_schedule.morph(
                                                                  "ring-break", "alpha", 1.0, 0.0, lambda_value)))
                                : 1.0;
    const double rm_alpha = (ring_making_ff != nullptr)
                                ? std::max(0.0, std::min(1.0, this->lambda_schedule.morph(
                                                                  "ring-make", "alpha", 0.0, 1.0, lambda_value)))
                                : 0.0;

    // coul_kappa levers decouple Coulomb onset from LJ onset: zero during
    // potential_swap/restraints_off/ring_open, ramps 0→1 in morph only.
    // This prevents spurious Coulomb attraction when atoms are still at
    // covalent distances during the ring_open stage.
    const double rb_coul_kappa = (ring_breaking_ff != nullptr)
                                     ? std::max(0.0, std::min(1.0, this->lambda_schedule.morph(
                                                                       "ring-break", "coul_kappa", 0.0, 1.0, lambda_value)))
                                     : 0.0;
    const double rm_coul_kappa = (ring_making_ff != nullptr)
                                     ? std::max(0.0, std::min(1.0, this->lambda_schedule.morph(
                                                                       "ring-make", "coul_kappa", 1.0, 0.0, lambda_value)))
                                     : 1.0;

    // change the parameters for all of the perturbable molecules
    for (int i = 0; i < this->perturbable_mols.count(); ++i)
    {
        const auto &perturbable_mol = this->perturbable_mols[i];
        const auto &start_idxs = this->start_indices[i];

        const auto &cache = this->lambda_cache.get(i, lambda_value);
        const auto &schedule = this->lambda_schedule.getMoleculeSchedule(i);

        // now update the forcefields
        int start_index = start_idxs.value("clj", -1);

        // record the index of the first atom in the perturbable molecule within
        // the original Sire system
        const auto start_atom_idx = perturbable_mol.getStartAtomIdx();

        if (start_index != -1 and cljff != 0)
        {
            auto morphed_charges = cache.morph(
                schedule,
                "clj", "charge",
                perturbable_mol.getCharges0(),
                perturbable_mol.getCharges1());

            const auto morphed_sigmas = cache.morph(
                schedule,
                "clj", "sigma",
                perturbable_mol.getSigmas0(),
                perturbable_mol.getSigmas1());

            const auto morphed_epsilons = cache.morph(
                schedule,
                "clj", "epsilon",
                perturbable_mol.getEpsilons0(),
                perturbable_mol.getEpsilons1());

            const auto morphed_alphas = cache.morph(
                schedule,
                "clj", "alpha",
                perturbable_mol.getAlphas0(),
                perturbable_mol.getAlphas1());

            const auto morphed_kappas = cache.morph(
                schedule,
                "clj", "kappa",
                perturbable_mol.getKappas0(),
                perturbable_mol.getKappas1());

            const auto morphed_charge_scale = cache.morph(
                schedule,
                "clj", "charge_scale",
                perturbable_mol.getChargeScales0(),
                perturbable_mol.getChargeScales1());

            const auto morphed_lj_scale = cache.morph(
                schedule,
                "clj", "lj_scale",
                perturbable_mol.getLJScales0(),
                perturbable_mol.getLJScales1());

            auto morphed_ghost_charges = cache.morph(
                schedule,
                "ghost/ghost", "charge",
                perturbable_mol.getCharges0(),
                perturbable_mol.getCharges1());

            const auto morphed_ghost_sigmas = cache.morph(
                schedule,
                "ghost/ghost", "sigma",
                perturbable_mol.getSigmas0(),
                perturbable_mol.getSigmas1());

            const auto morphed_ghost_epsilons = cache.morph(
                schedule,
                "ghost/ghost", "epsilon",
                perturbable_mol.getEpsilons0(),
                perturbable_mol.getEpsilons1());

            const auto morphed_ghost_alphas = cache.morph(
                schedule,
                "ghost/ghost", "alpha",
                perturbable_mol.getAlphas0(),
                perturbable_mol.getAlphas1());

            const auto morphed_ghost_kappas = cache.morph(
                schedule,
                "ghost/ghost", "kappa",
                perturbable_mol.getKappas0(),
                perturbable_mol.getKappas1());

            auto morphed_nonghost_charges = cache.morph(
                schedule,
                "ghost/non-ghost", "charge",
                perturbable_mol.getCharges0(),
                perturbable_mol.getCharges1());

            const auto morphed_nonghost_sigmas = cache.morph(
                schedule,
                "ghost/non-ghost", "sigma",
                perturbable_mol.getSigmas0(),
                perturbable_mol.getSigmas1());

            const auto morphed_nonghost_epsilons = cache.morph(
                schedule,
                "ghost/non-ghost", "epsilon",
                perturbable_mol.getEpsilons0(),
                perturbable_mol.getEpsilons1());

            const auto morphed_nonghost_alphas = cache.morph(
                schedule,
                "ghost/non-ghost", "alpha",
                perturbable_mol.getAlphas0(),
                perturbable_mol.getAlphas1());

            const auto morphed_nonghost_kappas = cache.morph(
                schedule,
                "ghost/non-ghost", "kappa",
                perturbable_mol.getKappas0(),
                perturbable_mol.getKappas1());

            auto morphed_ghost14_charges = cache.morph(
                schedule,
                "ghost-14", "charge",
                perturbable_mol.getCharges0(),
                perturbable_mol.getCharges1());

            const auto morphed_ghost14_sigmas = cache.morph(
                schedule,
                "ghost-14", "sigma",
                perturbable_mol.getSigmas0(),
                perturbable_mol.getSigmas1());

            const auto morphed_ghost14_epsilons = cache.morph(
                schedule,
                "ghost-14", "epsilon",
                perturbable_mol.getEpsilons0(),
                perturbable_mol.getEpsilons1());

            const auto morphed_ghost14_alphas = cache.morph(
                schedule,
                "ghost-14", "alpha",
                perturbable_mol.getAlphas0(),
                perturbable_mol.getAlphas1());

            const auto morphed_ghost14_kappas = cache.morph(
                schedule,
                "ghost-14", "kappa",
                perturbable_mol.getKappas0(),
                perturbable_mol.getKappas1());

            const auto morphed_ghost14_charge_scale = cache.morph(
                schedule,
                "ghost-14", "charge_scale",
                perturbable_mol.getChargeScales0(),
                perturbable_mol.getChargeScales1());

            const auto morphed_ghost14_lj_scale = cache.morph(
                schedule,
                "ghost-14", "lj_scale",
                perturbable_mol.getLJScales0(),
                perturbable_mol.getLJScales1());

            const int nparams = morphed_charges.count();

            bool embed_charges_changed = false;

            if (not embed_atoms.isEmpty())
            {
                for (int j = 0; j < nparams; ++j)
                {
                    if (embed_atoms.contains(start_atom_idx + j))
                    {
                        morphed_charges[j] *= embed_charge_scale;
                        morphed_ghost_charges[j] *= embed_charge_scale;
                        morphed_nonghost_charges[j] *= embed_charge_scale;
                        morphed_ghost14_charges[j] *= embed_charge_scale;
                        embed_charges_changed = embed_charge_scale_changed;
                    }
                }
            }

            // Detect whether any CLJ or ghost-14 parameters changed
            // clang-format off
            has_changed_cljff |= rest2_changed
                || embed_charges_changed
                || cache.hasChanged("clj", "charge")
                || cache.hasChanged("clj", "sigma")
                || cache.hasChanged("clj", "epsilon")
                || cache.hasChanged("clj", "alpha")
                || cache.hasChanged("clj", "kappa")
                || cache.hasChanged("clj", "charge_scale")
                || cache.hasChanged("clj", "lj_scale");

            has_changed_ghostff |= rest2_changed
                || embed_charges_changed
                || cache.hasChanged("ghost/ghost", "charge")
                || cache.hasChanged("ghost/ghost", "sigma")
                || cache.hasChanged("ghost/ghost", "epsilon")
                || cache.hasChanged("ghost/ghost", "alpha")
                || cache.hasChanged("ghost/ghost", "kappa")
                || cache.hasChanged("ghost/non-ghost", "charge")
                || cache.hasChanged("ghost/non-ghost", "sigma")
                || cache.hasChanged("ghost/non-ghost", "epsilon")
                || cache.hasChanged("ghost/non-ghost", "alpha")
                || cache.hasChanged("ghost/non-ghost", "kappa");

            has_changed_ghost14ff |= rest2_changed
                || embed_charges_changed
                || cache.hasChanged("ghost-14", "charge")
                || cache.hasChanged("ghost-14", "sigma")
                || cache.hasChanged("ghost-14", "epsilon")
                || cache.hasChanged("ghost-14", "alpha")
                || cache.hasChanged("ghost-14", "kappa")
                || cache.hasChanged("ghost-14", "charge_scale")
                || cache.hasChanged("ghost-14", "lj_scale");
            // clang-format on

            if (have_ghost_atoms)
            {
                for (int j = 0; j < nparams; ++j)
                {
                    const bool is_from_ghost = perturbable_mol.getFromGhostIdxs().contains(j);
                    const bool is_to_ghost = perturbable_mol.getToGhostIdxs().contains(j);

                    double scale = 1.0;
                    double sqrt_scale = 1.0;

                    // apply the REST2 scaling.
                    if (perturbable_mol.isRest2(j))
                    {
                        scale = rest2_scale;
                        sqrt_scale = sqrt_rest2_scale;
                    }

                    // reduced charge
                    custom_params[0] = sqrt_scale * morphed_ghost_charges[j];
                    // half_sigma
                    custom_params[1] = 0.5 * morphed_ghost_sigmas[j];
                    // two_sqrt_epsilon
                    custom_params[2] = 2.0 * sqrt_scale * std::sqrt(morphed_ghost_epsilons[j]);
                    // alpha
                    custom_params[3] = morphed_ghost_alphas[j];
                    // kappa
                    custom_params[4] = morphed_ghost_kappas[j];

                    // clamp alpha between 0 and 1
                    if (custom_params[3] < 0)
                        custom_params[3] = 0;
                    else if (custom_params[3] > 1)
                        custom_params[3] = 1;

                    // clamp kappa between 0 and 1
                    if (custom_params[4] < 0)
                        custom_params[4] = 0;
                    else if (custom_params[4] > 1)
                        custom_params[4] = 1;

                    ghost_ghostff->setParticleParameters(start_index + j, custom_params);

                    // reduced charge
                    custom_params[0] = sqrt_scale * morphed_nonghost_charges[j];
                    // half_sigma
                    custom_params[1] = 0.5 * morphed_nonghost_sigmas[j];
                    // two_sqrt_epsilon
                    custom_params[2] = 2.0 * sqrt_scale * std::sqrt(morphed_nonghost_epsilons[j]);
                    // alpha
                    custom_params[3] = morphed_nonghost_alphas[j];
                    // kappa
                    custom_params[4] = morphed_nonghost_kappas[j];

                    // clamp alpha between 0 and 1
                    if (custom_params[3] < 0)
                        custom_params[3] = 0;
                    else if (custom_params[3] > 1)
                        custom_params[3] = 1;

                    // clamp kappa between 0 and 1
                    if (custom_params[4] < 0)
                        custom_params[4] = 0;
                    else if (custom_params[4] > 1)
                        custom_params[4] = 1;

                    ghost_nonghostff->setParticleParameters(start_index + j, custom_params);

                    if (is_from_ghost or is_to_ghost)
                    {
                        // don't set the LJ parameters in the cljff
                        cljff->setParticleParameters(start_index + j, sqrt_scale * morphed_charges[j], 0.0, 0.0);
                    }
                    else
                    {
                        cljff->setParticleParameters(
                            start_index + j, sqrt_scale * morphed_charges[j],
                            morphed_sigmas[j], scale * morphed_epsilons[j]);
                    }
                }
            }
            else
            {
                for (int j = 0; j < nparams; ++j)
                {
                    double scale = 1.0;
                    double sqrt_scale = 1.0;

                    // apply the REST2 scaling.
                    if (perturbable_mol.isRest2(j))
                    {
                        scale = rest2_scale;
                        sqrt_scale = sqrt_rest2_scale;
                    }

                    cljff->setParticleParameters(start_index + j, sqrt_scale * morphed_charges[j],
                                                 morphed_sigmas[j], scale * morphed_epsilons[j]);
                }
            }

            const auto idxs = perturbable_mol.getExceptionIndicies("clj");

            if (not idxs.isEmpty())
            {
                const auto exception_atoms = perturbable_mol.getExceptionAtoms();

                for (int j = 0; j < exception_atoms.count(); ++j)
                {
                    const auto &atoms = exception_atoms[j];

                    const auto atom0 = boost::get<0>(atoms);
                    const auto atom1 = boost::get<1>(atoms);

                    auto coul_14_scale = morphed_charge_scale[j];
                    auto lj_14_scale = morphed_lj_scale[j];

                    const bool atom0_is_ghost = perturbable_mol.isGhostAtom(atom0);
                    const bool atom1_is_ghost = perturbable_mol.isGhostAtom(atom1);

                    auto p = get_exception(atom0, atom1,
                                           start_index, coul_14_scale, lj_14_scale,
                                           morphed_charges, morphed_sigmas, morphed_epsilons,
                                           morphed_alphas, morphed_kappas);

                    double scale = 1.0;

                    // apply the REST2 scaling.
                    if (perturbable_mol.isRest2(atom0) and perturbable_mol.isRest2(atom1))
                    {
                        scale = rest2_scale;
                    }

                    // ring-breaking/making pairs have idx=-1 (their CLJ
                    // exception is fixed at 1e-9 and must not be updated;
                    // the ring force handles the interaction via global params)
                    if (boost::get<0>(idxs[j]) == -1)
                        continue;

                    // don't set LJ terms for ghost atoms
                    if (atom0_is_ghost or atom1_is_ghost)
                    {
                        // are the atoms perturbing from ghosts?
                        const auto from_ghost0 = perturbable_mol.getFromGhostIdxs().contains(atom0);
                        const auto from_ghost1 = perturbable_mol.getFromGhostIdxs().contains(atom1);
                        // are the atoms perturbing to ghosts?
                        const auto to_ghost0 = perturbable_mol.getToGhostIdxs().contains(atom0);
                        const auto to_ghost1 = perturbable_mol.getToGhostIdxs().contains(atom1);

                        // is this interaction between an to/from ghost atom?
                        const auto to_from_ghost = (from_ghost0 and to_ghost1) or (from_ghost1 and to_ghost0);

                        // to/from ghosts never interact, so have no Coulomb
                        cljff->setExceptionParameters(
                            boost::get<0>(idxs[j]),
                            boost::get<0>(p), boost::get<1>(p),
                            to_from_ghost ? 0.0 : boost::get<2>(p) * scale, 1e-9, 1e-9);

                        // exclude 14s for to/from ghost interactions
                        if (not to_from_ghost and ghost_14ff != 0)
                        {
                            // this is a 1-4 parameter - need to update
                            // the ghost 1-4 forcefield
                            int nbidx = boost::get<1>(idxs[j]);

                            if (nbidx < 0)
                                throw SireError::program_bug(QObject::tr(
                                                                 "Unset NB14 index for a ghost atom?"),
                                                             CODELOC);

                            coul_14_scale = morphed_ghost14_charge_scale[j];
                            lj_14_scale = morphed_ghost14_lj_scale[j];

                            const auto p = get_exception(atom0, atom1,
                                                         start_index, coul_14_scale, lj_14_scale,
                                                         morphed_ghost14_charges,
                                                         morphed_ghost14_sigmas,
                                                         morphed_ghost14_epsilons,
                                                         morphed_ghost14_alphas,
                                                         morphed_ghost14_kappas);

                            // parameters are q, sigma, four_epsilon and alpha
                            std::vector<double> params14 = {
                                boost::get<2>(p) * scale,
                                boost::get<3>(p),
                                4.0 * boost::get<4>(p) * scale,
                                boost::get<5>(p),
                                boost::get<6>(p)};

                            ghost_14ff->setBondParameters(nbidx,
                                                          boost::get<0>(p),
                                                          boost::get<1>(p),
                                                          params14);
                        }
                    }
                    else
                    {
                        cljff->setExceptionParameters(
                            boost::get<0>(idxs[j]),
                            boost::get<0>(p), boost::get<1>(p),
                            boost::get<2>(p) * scale, boost::get<3>(p),
                            boost::get<4>(p) * scale);
                    }
                }
            }

            // Exceptions that are normal pairs in an end state need the reaction
            // field correction there, interpolated with the charge scale lever.
            const auto rf_exception_idxs = perturbable_mol.getRFExceptionIndicies();

            if (exception_rff != 0 and not rf_exception_idxs.isEmpty())
            {
                const auto exception_atoms = perturbable_mol.getExceptionAtoms();
                const auto charge_scales0 = perturbable_mol.getChargeScales0();
                const auto charge_scales1 = perturbable_mol.getChargeScales1();
                const auto lj_scales0 = perturbable_mol.getLJScales0();
                const auto lj_scales1 = perturbable_mol.getLJScales1();

                for (const auto &rf_idx : rf_exception_idxs)
                {
                    const int j = boost::get<0>(rf_idx);
                    const auto atom0 = boost::get<0>(exception_atoms[j]);
                    const auto atom1 = boost::get<1>(exception_atoms[j]);

                    // a pair is only a normal pair if neither scale is applied
                    const bool is_normal0 = charge_scales0[j] == 1.0 and lj_scales0[j] == 1.0;
                    const bool is_normal1 = charge_scales1[j] == 1.0 and lj_scales1[j] == 1.0;

                    const double is_normal = schedule.morph("clj", "charge_scale",
                                                            is_normal0 ? 1.0 : 0.0,
                                                            is_normal1 ? 1.0 : 0.0,
                                                            lambda_value);

                    // match the REST2 scaling of the exception
                    const double scale = (perturbable_mol.isRest2(atom0) and perturbable_mol.isRest2(atom1))
                                             ? rest2_scale
                                             : 1.0;

                    exception_rff->setBondParameters(
                        boost::get<1>(rf_idx), atom0 + start_index, atom1 + start_index,
                        {is_normal * scale * morphed_charges[atom0] * morphed_charges[atom1]});
                }
            }

            // The hard Coulomb for the intramolecular ghost/ghost pairs is an
            // exception, and the soft-core terms use the ghost/ghost levers.
            const auto ghost_pair_idxs = perturbable_mol.getGhostPairIndicies();

            if (not ghost_pair_idxs.isEmpty())
            {
                const auto ghost_pair_atoms = perturbable_mol.getGhostPairAtoms();

                for (int j = 0; j < ghost_pair_atoms.count(); ++j)
                {
                    const auto atom0 = boost::get<0>(ghost_pair_atoms[j]);
                    const auto atom1 = boost::get<1>(ghost_pair_atoms[j]);

                    // match the per-particle REST2 scaling of the non-bonded forces
                    const double scale = (perturbable_mol.isRest2(atom0) ? sqrt_rest2_scale : 1.0) *
                                         (perturbable_mol.isRest2(atom1) ? sqrt_rest2_scale : 1.0);

                    const double charge = scale * morphed_charges[atom0] * morphed_charges[atom1];

                    cljff->setExceptionParameters(
                        boost::get<0>(ghost_pair_idxs[j]),
                        atom0 + start_index, atom1 + start_index,
                        charge, 1e-9, 1e-9);

                    if (ghost_pair_rff != 0)
                        ghost_pair_rff->setBondParameters(boost::get<1>(ghost_pair_idxs[j]),
                                                          atom0 + start_index, atom1 + start_index,
                                                          {charge});

                    if (ghost_pairff != 0)
                    {
                        const auto p = get_exception(atom0, atom1,
                                                     start_index, 1.0, 1.0,
                                                     morphed_ghost_charges,
                                                     morphed_ghost_sigmas,
                                                     morphed_ghost_epsilons,
                                                     morphed_ghost_alphas,
                                                     morphed_ghost_kappas);

                        std::vector<double> params = {
                            boost::get<2>(p) * scale,
                            boost::get<3>(p),
                            4.0 * boost::get<4>(p) * scale,
                            boost::get<5>(p),
                            boost::get<6>(p)};

                        ghost_pairff->setBondParameters(boost::get<1>(ghost_pair_idxs[j]),
                                                        boost::get<0>(p),
                                                        boost::get<1>(p),
                                                        params);
                    }
                }
            }
        }

        // Update CLJ exceptions for ring-breaking pairs.
        // The CLJ exception carries coul_kappa*q_a0*q_a1 for the hard Coulomb,
        // with a separate correction for reaction field. coul_kappa is zero during
        // potential_swap/restraints_off/ring_open and ramps 0→1 in morph only,
        // so Coulomb only activates once the LJ softcore has already separated
        // the atoms. The CustomBondForce handles softcore LJ only (no q param).
        if (cljff != nullptr and ring_breaking_ff != nullptr)
        {
            const auto rb_exc = perturbable_mol.getExceptionIndicies("ring-break");
            for (int j = 0; j < rb_exc.count(); ++j)
            {
                const int clj_idx = boost::get<0>(rb_exc[j]);
                if (clj_idx < 0)
                    continue;
                int rb_ea0, rb_ea1;
                double rb_old_charge, rb_old_sig, rb_old_eps;
                cljff->getExceptionParameters(clj_idx, rb_ea0, rb_ea1,
                                              rb_old_charge, rb_old_sig, rb_old_eps);
                double q_a0, sig_a0, eps_a0;
                double q_a1, sig_a1, eps_a1;
                cljff->getParticleParameters(rb_ea0, q_a0, sig_a0, eps_a0);
                cljff->getParticleParameters(rb_ea1, q_a1, sig_a1, eps_a1);
                const double rb_new_charge = rb_coul_kappa * q_a0 * q_a1;
                if (rb_new_charge != rb_old_charge)
                {
                    cljff->setExceptionParameters(clj_idx, rb_ea0, rb_ea1,
                                                  rb_new_charge, 1e-9, 1e-9);

                    if (ring_breaking_rff != nullptr)
                        ring_breaking_rff->setBondParameters(boost::get<1>(rb_exc[j]),
                                                             rb_ea0, rb_ea1, {rb_new_charge});

                    has_changed_cljff = true;
                }
            }
        }

        if (cljff != nullptr and ring_making_ff != nullptr)
        {
            const auto rm_exc = perturbable_mol.getExceptionIndicies("ring-make");
            for (int j = 0; j < rm_exc.count(); ++j)
            {
                const int clj_idx = boost::get<0>(rm_exc[j]);
                if (clj_idx < 0)
                    continue;
                int rm_ea0, rm_ea1;
                double rm_old_charge, rm_old_sig, rm_old_eps;
                cljff->getExceptionParameters(clj_idx, rm_ea0, rm_ea1,
                                              rm_old_charge, rm_old_sig, rm_old_eps);
                double q_a0, sig_a0, eps_a0;
                double q_a1, sig_a1, eps_a1;
                cljff->getParticleParameters(rm_ea0, q_a0, sig_a0, eps_a0);
                cljff->getParticleParameters(rm_ea1, q_a1, sig_a1, eps_a1);
                const double rm_new_charge = rm_coul_kappa * q_a0 * q_a1;
                if (rm_new_charge != rm_old_charge)
                {
                    cljff->setExceptionParameters(clj_idx, rm_ea0, rm_ea1,
                                                  rm_new_charge, 1e-9, 1e-9);

                    if (ring_making_rff != nullptr)
                        ring_making_rff->setBondParameters(boost::get<1>(rm_exc[j]),
                                                           rm_ea0, rm_ea1, {rm_new_charge});

                    has_changed_cljff = true;
                }
            }
        }

        // update all of the perturbable constraints
        if (update_constraints)
        {
            auto perturbable_constraints = perturbable_mol.getPerturbableConstraints();

            const auto &idxs = boost::get<0>(perturbable_constraints);
            const auto &r0_0 = boost::get<1>(perturbable_constraints);
            const auto &r0_1 = boost::get<2>(perturbable_constraints);

            if (not idxs.isEmpty())
            {
                const auto morphed_constraint_length = cache.morph(
                    schedule,
                    "bond", "bond_length", "constraint",
                    r0_0, r0_1);

                for (int j = 0; j < idxs.count(); ++j)
                {
                    const auto idx = idxs[j];

                    const auto constraint_length = morphed_constraint_length[j];

                    int particle1, particle2;
                    double orig_distance;

                    system.getConstraintParameters(idx, particle1, particle2, orig_distance);

                    if (orig_distance != constraint_length)
                    {
                        system.setConstraintParameters(idx, particle1, particle2, constraint_length);
                        have_constraints_changed = true;
                    }
                }
            }
        }

        start_index = start_idxs.value("bond", -1);

        if (start_index != -1 and bondff != 0)
        {
            const auto morphed_bond_k = cache.morph(
                schedule,
                "bond", "bond_k",
                perturbable_mol.getBondKs0(),
                perturbable_mol.getBondKs1());

            const auto morphed_bond_length = cache.morph(
                schedule,
                "bond", "bond_length",
                perturbable_mol.getBondLengths0(),
                perturbable_mol.getBondLengths1());

            const int nparams = morphed_bond_k.count();

            has_changed_bondff |= cache.hasChanged("bond", "bond_k") || cache.hasChanged("bond", "bond_length");

            for (int j = 0; j < nparams; ++j)
            {
                const int index = start_index + j;

                int particle1, particle2;
                double length, k;

                bondff->getBondParameters(index, particle1, particle2,
                                          length, k);

                bondff->setBondParameters(index, particle1, particle2,
                                          morphed_bond_length[j],
                                          morphed_bond_k[j]);
            }
        }

        start_index = start_idxs.value("angle", -1);

        if (start_index != -1 and angff != 0)
        {
            const auto morphed_angle_k = cache.morph(
                schedule,
                "angle", "angle_k",
                perturbable_mol.getAngleKs0(),
                perturbable_mol.getAngleKs1());

            const auto morphed_angle_size = cache.morph(
                schedule,
                "angle", "angle_size",
                perturbable_mol.getAngleSizes0(),
                perturbable_mol.getAngleSizes1());

            const int nparams = morphed_angle_k.count();

            has_changed_angff |= cache.hasChanged("angle", "angle_k") || cache.hasChanged("angle", "angle_size");

            for (int j = 0; j < nparams; ++j)
            {
                const int index = start_index + j;

                int particle1, particle2, particle3;
                double size, k;

                angff->getAngleParameters(index,
                                          particle1, particle2, particle3,
                                          size, k);

                angff->setAngleParameters(index,
                                          particle1, particle2, particle3,
                                          morphed_angle_size[j],
                                          morphed_angle_k[j]);
            }
        }

        start_index = start_idxs.value("torsion", -1);

        if (start_index != -1 and dihff != 0)
        {
            const auto morphed_torsion_phase = cache.morph(
                schedule,
                "torsion", "torsion_phase",
                perturbable_mol.getTorsionPhases0(),
                perturbable_mol.getTorsionPhases1());

            const auto morphed_torsion_k = cache.morph(
                schedule,
                "torsion", "torsion_k",
                perturbable_mol.getTorsionKs0(),
                perturbable_mol.getTorsionKs1());

            const int nparams = morphed_torsion_k.count();

            const auto is_improper = perturbable_mol.getIsImproper();

            has_changed_dihff |= rest2_changed || cache.hasChanged("torsion", "torsion_k") || cache.hasChanged("torsion", "torsion_phase");

            for (int j = 0; j < nparams; ++j)
            {
                const int index = start_index + j;

                int particle1, particle2, particle3, particle4;
                double phase, k;
                int periodicity;

                dihff->getTorsionParameters(index,
                                            particle1, particle2,
                                            particle3, particle4,
                                            periodicity, phase, k);

                // get the indices of the particles in the Sire molecule
                const auto atom1 = particle1 - start_atom_idx;
                const auto atom2 = particle2 - start_atom_idx;
                const auto atom3 = particle3 - start_atom_idx;
                const auto atom4 = particle4 - start_atom_idx;

                // Only apply the REST2 scaling factor if this is a proper dihedral
                // and all atoms are in the REST2 region.
                double scale = 1.0;
                if (not is_improper[j] and
                    perturbable_mol.isRest2(atom1) and
                    perturbable_mol.isRest2(atom2) and
                    perturbable_mol.isRest2(atom3) and
                    perturbable_mol.isRest2(atom4))
                {
                    scale = rest2_scale;
                }

                dihff->setTorsionParameters(index,
                                            particle1, particle2,
                                            particle3, particle4,
                                            periodicity,
                                            morphed_torsion_phase[j],
                                            morphed_torsion_k[j] * scale);
            }
        }

        // update CMAP parameters for this perturbable molecule
        start_index = start_idxs.value("cmap", -1);

        if (start_index != -1 and cmapff != 0)
        {
            const auto &grid0 = perturbable_mol.getCMAPGrids0();
            const auto &grid1 = perturbable_mol.getCMAPGrids1();
            const auto &sizes = perturbable_mol.getCMAPGridSizes();
            const auto &atoms = perturbable_mol.getCMAPAtoms();

            // morph all grid values together using the lambda schedule
            const auto morphed_grids = cache.morph(
                schedule,
                "cmap", "cmap_grid",
                grid0,
                grid1);

            if (rest2_changed or cache.hasChanged("cmap", "cmap_grid"))
            {
                has_changed_cmap = true;

                int offset = 0;

                for (int j = 0; j < sizes.count(); ++j)
                {
                    const int N = sizes[j];
                    const int map_size = N * N;

                    // CMAP is always a proper backbone dihedral pair, never improper.
                    // Apply REST2 scaling if all 5 atoms are within the REST2 region.
                    double scale = 1.0;

                    const auto &cmap_atms = atoms[j];

                    if (perturbable_mol.isRest2(boost::get<0>(cmap_atms)) and
                        perturbable_mol.isRest2(boost::get<1>(cmap_atms)) and
                        perturbable_mol.isRest2(boost::get<2>(cmap_atms)) and
                        perturbable_mol.isRest2(boost::get<3>(cmap_atms)) and
                        perturbable_mol.isRest2(boost::get<4>(cmap_atms)))
                    {
                        scale = rest2_scale;
                    }

                    std::vector<double> energy(map_size);

                    for (int k = 0; k < map_size; ++k)
                    {
                        energy[k] = morphed_grids[offset + k] * scale;
                    }

                    cmapff->setMapParameters(start_index + j, N, energy);
                    offset += map_size;
                }
            }
        }
    }

    // scale the MM interactions between QM atoms in different molecules
    // from fully on (MM, lambda = 0) to fully off (QM, lambda = 1)
    if (cljff != nullptr and not qm_exception_idxs.isEmpty())
    {
        const double coul_scale = this->lambda_schedule.morph(
            "clj", "charge_scale", 1.0, 0.0, lambda_value);
        const double lj_scale = this->lambda_schedule.morph(
            "clj", "lj_scale", 1.0, 0.0, lambda_value);

        for (const auto &idx : qm_exception_idxs)
        {
            int atom0, atom1;
            double old_charge, old_sigma, old_epsilon;
            cljff->getExceptionParameters(idx, atom0, atom1,
                                          old_charge, old_sigma, old_epsilon);

            double q0, sig0, eps0;
            double q1, sig1, eps1;
            cljff->getParticleParameters(atom0, q0, sig0, eps0);
            cljff->getParticleParameters(atom1, q1, sig1, eps1);

            const double charge = coul_scale * q0 * q1;
            double sigma = 0.5 * (sig0 + sig1);
            double epsilon = lj_scale * std::sqrt(eps0 * eps1);

            // stop OpenMM from turning this exception into an exclusion
            if (charge == 0 and epsilon == 0)
            {
                sigma = 1e-9;
                epsilon = 1e-9;
            }

            if (charge != old_charge or sigma != old_sigma or epsilon != old_epsilon)
            {
                cljff->setExceptionParameters(idx, atom0, atom1,
                                              charge, sigma, epsilon);
                has_changed_cljff = true;
            }
        }
    }

    // update the parameters in the context for forces whose parameters changed
    if (has_changed_cljff and cljff)
        cljff->updateParametersInContext(context);

    if (has_changed_cljff)
    {
        if (ghost_pair_rff)
            ghost_pair_rff->updateParametersInContext(context);
        if (ring_breaking_rff)
            ring_breaking_rff->updateParametersInContext(context);
        if (ring_making_rff)
            ring_making_rff->updateParametersInContext(context);
        if (exception_rff)
            exception_rff->updateParametersInContext(context);
    }

    if (has_changed_ghostff)
    {
        if (ghost_ghostff)
            ghost_ghostff->updateParametersInContext(context);
        if (ghost_nonghostff)
            ghost_nonghostff->updateParametersInContext(context);
        if (ghost_pairff)
            ghost_pairff->updateParametersInContext(context);
    }

#ifdef SIRE_USE_CUSTOMVOLUMEFORCE
    // Update the ghost LJ dispersion correction via the CustomVolumeForce.
    // At r > rc the soft-core shift is negligible, so the standard closed-form
    // LJ tail integral applies. Results are cached per lambda state.
    auto ghost_lrc_ff = this->getForce<OpenMM::CustomVolumeForce>("ghost-lrc", system);
    if (ghost_lrc_ff != nullptr && ghost_ghostff != nullptr && ghost_nonghostff != nullptr)
    {
        const qint64 lam_key = qRound64(lambda_value * 1e5);
        double lrc_coeff = 0.0;

        if (this->lrc_coeff_cache.contains(lam_key))
        {
            lrc_coeff = this->lrc_coeff_cache[lam_key];
        }
        else
        {
            const double cutoff = ghost_ghostff->getCutoffDistance();
            const double rc3 = cutoff * cutoff * cutoff;
            const double rc9 = rc3 * rc3 * rc3;
            const double four_pi = 4.0 * SireMaths::pi;

            // Interaction group sets: ghost atoms and non-ghost atoms.
            std::set<int> ghost_set, dummy_set, nonghost_set;
            ghost_ghostff->getInteractionGroupParameters(0, ghost_set, dummy_set);
            ghost_nonghostff->getInteractionGroupParameters(0, dummy_set, nonghost_set);

            // Cache half_sigma and two_sqrt_epsilon for each ghost atom.
            QHash<int, QPair<double, double>> ghost_params;
            for (int i : ghost_set)
            {
                std::vector<double> p;
                ghost_ghostff->getParticleParameters(i, p);
                ghost_params[i] = {p[1], p[2]}; // half_sigma, two_sqrt_epsilon
            }

            // Cache non-ghost params.
            QHash<int, QPair<double, double>> nonghost_params;
            for (int j : nonghost_set)
            {
                std::vector<double> p;
                ghost_nonghostff->getParticleParameters(j, p);
                nonghost_params[j] = {p[1], p[2]};
            }

            // ghost-ghost unique pairs (i < j).
            for (auto it_i = ghost_set.cbegin(); it_i != ghost_set.cend(); ++it_i)
            {
                const auto &pi = ghost_params[*it_i];
                auto it_j = it_i;
                for (++it_j; it_j != ghost_set.cend(); ++it_j)
                {
                    const auto &pj = ghost_params[*it_j];
                    const double sig = pi.first + pj.first;
                    const double sig2 = sig * sig;
                    const double sig6 = sig2 * sig2 * sig2;
                    const double eps_pair = pi.second * pj.second;
                    lrc_coeff += four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
                }
            }

            // ghost-nonghost all pairs.
            for (auto it_i = ghost_set.cbegin(); it_i != ghost_set.cend(); ++it_i)
            {
                const auto &pi = ghost_params[*it_i];
                for (int j : nonghost_set)
                {
                    const auto &pj = nonghost_params[j];
                    const double sig = pi.first + pj.first;
                    const double sig2 = sig * sig;
                    const double sig6 = sig2 * sig2 * sig2;
                    const double eps_pair = pi.second * pj.second;
                    lrc_coeff += four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
                }
            }

            this->lrc_coeff_cache[lam_key] = lrc_coeff;
        }

        context.setParameter("lrc_coeff", lrc_coeff);

        // lrc_scale defaults to 1.0 (no effect). Schedules that fix epsilon
        // (e.g. Beutler softcore) should set a force-specific equation for
        // lever "lrc_scale" on force "ghost-lrc" to scale it to zero as the
        // ghost is annihilated/decoupled.
        double lrc_scale = this->lambda_schedule.morph(
            "ghost-lrc", "lrc_scale", 1.0, 1.0, lambda_value);
        context.setParameter("lrc_scale", lrc_scale);
    }
#endif // SIRE_USE_CUSTOMVOLUMEFORCE

    // Update ring-breaking/making softcore force global parameters using the
    // values pre-computed before the per-mol loop (rb_alpha/kappa, rm_alpha/kappa).
    if (ring_breaking_ff != nullptr)
    {
        has_changed_ring_breaking_ff |=
            (rb_alpha != context.getParameter("ring_break_alpha"));
        context.setParameter("ring_break_alpha", rb_alpha);
    }

    if (ring_making_ff != nullptr)
    {
        has_changed_ring_making_ff |=
            (rm_alpha != context.getParameter("ring_make_alpha"));
        context.setParameter("ring_make_alpha", rm_alpha);
    }

    if (ring_breaking_ff and has_changed_ring_breaking_ff)
        ring_breaking_ff->updateParametersInContext(context);

    if (ring_making_ff and has_changed_ring_making_ff)
        ring_making_ff->updateParametersInContext(context);

#ifdef SIRE_USE_CUSTOMVOLUMEFORCE
    // Update the NonbondedForce (background) LRC via its own CustomVolumeForce.
    // Ghost atoms have epsilon=0 in cljff so they contribute nothing naturally.
    auto background_lrc_ff = this->getForce<OpenMM::CustomVolumeForce>("background-lrc", system);
    if (background_lrc_ff != nullptr && cljff != nullptr)
    {
        const qint64 lam_key = qRound64(lambda_value * 1e5);
        double lrc_coeff = 0.0;

        if (this->background_lrc_coeff_cache.contains(lam_key))
        {
            lrc_coeff = this->background_lrc_coeff_cache[lam_key];
        }
        else
        {
            const double cutoff = cljff->getCutoffDistance();
            const double rc3 = cutoff * cutoff * cutoff;
            const double rc9 = rc3 * rc3 * rc3;
            const double four_pi = 4.0 * SireMaths::pi;

            // Classify particles by (sigma, epsilon); ghost atoms (epsilon=0),
            // virtual sites, and GCMC water atoms are skipped.
            std::map<std::pair<double, double>, int> class_counts;
            for (int i = 0; i < cljff->getNumParticles(); ++i)
            {
                double charge, sigma, epsilon;
                cljff->getParticleParameters(i, charge, sigma, epsilon);
                if (epsilon == 0.0)
                    continue;
                if (!gcmc_water_atoms.isEmpty() && gcmc_water_atoms.contains(i))
                    continue;
                class_counts[{sigma, epsilon}]++;
            }

            // Diagonal pairs (same class, unique i<j).
            for (const auto &[key, n] : class_counts)
            {
                const double n_pairs = static_cast<double>(n) * (n - 1) * 0.5;
                if (n_pairs == 0.0)
                    continue;
                const double sig2 = key.first * key.first;
                const double sig6 = sig2 * sig2 * sig2;
                const double eps_pair = 4.0 * key.second;
                lrc_coeff += n_pairs * four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
            }

            // Off-diagonal pairs (class i != class j).
            for (auto it1 = class_counts.cbegin(); it1 != class_counts.cend(); ++it1)
            {
                auto it2 = it1;
                for (++it2; it2 != class_counts.cend(); ++it2)
                {
                    const double sigma_ij = 0.5 * (it1->first.first + it2->first.first);
                    const double eps_pair = 4.0 * std::sqrt(it1->first.second * it2->first.second);
                    const double n_pairs = static_cast<double>(it1->second) * it2->second;
                    const double sig2 = sigma_ij * sigma_ij;
                    const double sig6 = sig2 * sig2 * sig2;
                    lrc_coeff += n_pairs * four_pi * eps_pair * sig6 * (sig6 / (9.0 * rc9) - 1.0 / (3.0 * rc3));
                }
            }

            this->background_lrc_coeff_cache[lam_key] = lrc_coeff;
        }

        context.setParameter("lrc_background", lrc_coeff);
    }
#endif // SIRE_USE_CUSTOMVOLUMEFORCE

    if (ghost_14ff and has_changed_ghost14ff)
        ghost_14ff->updateParametersInContext(context);

    if (bondff and has_changed_bondff)
        bondff->updateParametersInContext(context);

    if (angff and has_changed_angff)
        angff->updateParametersInContext(context);

    if (dihff and has_changed_dihff)
        dihff->updateParametersInContext(context);

    if (cmapff and has_changed_cmap)
        cmapff->updateParametersInContext(context);

    // now update any restraints that are scaled
    for (const auto &restraint : this->name_to_restraintidx.keys())
    {
        // restraints always morph between 1 and 1 (i.e. they fully
        // follow whatever is set by lambda, e.g. 'initial*lambda'
        // to switch them on, or `final*lambda` to switch them off)
        const double rho = lambda_schedule.morph("*",
                                                 restraint,
                                                 1.0, 1.0,
                                                 lambda_value);

        const double prev_rho = last_restraint_rho.value(restraint, -1.0);
        last_restraint_rho[restraint] = rho;
        last_changed_forces[restraint] = (rho != prev_rho);

        if (rho != prev_rho)
        {
            for (auto &ff : this->getRestraints(restraint, system))
            {
                if (ff != 0)
                {
                    this->updateRestraintInContext(*ff, rho, context);
                }
            }
        }
    }

    // we need to reinitialize the context if the constraints have changed
    // since updating the parameters in the system will not update the context
    // itself
    if (have_constraints_changed)
    {
        // reinitialize the context, preserving the state
        context.reinitialize(true);
    }

    // record which named forces had parameters changed in this call
    last_changed_forces["clj"] = has_changed_cljff;
    last_changed_forces["ghost/ghost"] = has_changed_ghostff;
    last_changed_forces["ghost/non-ghost"] = has_changed_ghostff;
    last_changed_forces["ghost-lrc"] = has_changed_ghostff;
    last_changed_forces["background-lrc"] = has_changed_cljff;
    last_changed_forces["gcmc-lrc"] = false;
    last_changed_forces["ghost-14"] = has_changed_ghost14ff;
    last_changed_forces["ring-break"] = has_changed_ring_breaking_ff;
    last_changed_forces["ring-make"] = has_changed_ring_making_ff;
    last_changed_forces["bond"] = has_changed_bondff;
    last_changed_forces["angle"] = has_changed_angff;
    last_changed_forces["torsion"] = has_changed_dihff;
    last_changed_forces["cmap"] = has_changed_cmap;
    if (qmff == 0)
        last_changed_forces["qmff"] = false;

    return lambda_value;
}

/** Update the parameters for a CustomCompoundBondForce for scale factor 'rho'
 *  in the passed context */
void _update_restraint_in_context(OpenMM::CustomCompoundBondForce *ff, double rho,
                                  OpenMM::Context &context)
{
    if (ff == 0)
        throw SireError::invalid_cast(QObject::tr(
                                          "Unable to cast the restraint force to an OpenMM::CustomCompoundBondForce, "
                                          "despite it reporting that is was an object of this type..."),
                                      CODELOC);

    const int nbonds = ff->getNumBonds();

    if (nbonds == 0)
        // nothing to update
        return;

    const int nparams = ff->getNumPerBondParameters();

    if (nparams == 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "Unable to set 'rho' for this restraint as it has no custom parameters!"),
                                            CODELOC);

    // we set the first parameter - we can see what the current value
    // is from the first restraint. This is because rho should be the
    // first parameter and have the same value for all restraints
    std::vector<double> custom_params;
    std::vector<qint32> particles;

    custom_params.resize(nparams);
    particles.resize(ff->getNumParticlesPerBond());

    ff->getBondParameters(0, particles, custom_params);

    if (custom_params[0] == rho)
        // nothing to do - it is already equal to this value
        return;

    for (int i = 0; i < nbonds; ++i)
    {
        ff->getBondParameters(i, particles, custom_params);
        custom_params[0] = rho;
        ff->setBondParameters(i, particles, custom_params);
    }

    ff->updateParametersInContext(context);
}

/** Update the parameters for a CustomAngleForce for scale factor 'rho'
 *  in the passed context */
void _update_restraint_in_context(OpenMM::CustomAngleForce *ff, double rho,
                                  OpenMM::Context &context)
{
    if (ff == 0)
        throw SireError::invalid_cast(QObject::tr(
                                          "Unable to cast the restraint force to an OpenMM::CustomAngleForce, "
                                          "despite it reporting that is was an object of this type..."),
                                      CODELOC);

    const int nangles = ff->getNumAngles();

    if (nangles == 0)
        // nothing to update
        return;

    const int nparams = ff->getNumPerAngleParameters();

    if (nparams == 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "Unable to set 'rho' for this restraint as it has no custom parameters!"),
                                            CODELOC);

    // we set the first parameter - we can see what the current value
    // is from the first restraint. This is because rho should be the
    // first parameter and have the same value for all restraints
    std::vector<double> custom_params;
    custom_params.resize(nparams);
    int atom0, atom1, atom2;

    ff->getAngleParameters(0, atom0, atom1, atom2, custom_params);

    if (custom_params[0] == rho)
        // nothing to do - it is already equal to this value
        return;

    for (int i = 0; i < nangles; ++i)
    {
        ff->getAngleParameters(i, atom0, atom1, atom2, custom_params);
        custom_params[0] = rho;
        ff->setAngleParameters(i, atom0, atom1, atom2, custom_params);
    }

    ff->updateParametersInContext(context);
}

/** Update the parameters for a CustomTorsionForce for scale factor 'rho'
 *  in the passed context */
void _update_restraint_in_context(OpenMM::CustomTorsionForce *ff, double rho,
                                  OpenMM::Context &context)
{
    if (ff == 0)
        throw SireError::invalid_cast(QObject::tr(
                                          "Unable to cast the restraint force to an OpenMM::CustomTorsionForce, "
                                          "despite it reporting that is was an object of this type..."),
                                      CODELOC);

    const int ntorsions = ff->getNumTorsions();

    if (ntorsions == 0)
        // nothing to update
        return;

    const int nparams = ff->getNumPerTorsionParameters();

    if (nparams == 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "Unable to set 'rho' for this restraint as it has no custom parameters!"),
                                            CODELOC);

    // we set the first parameter - we can see what the current value
    // is from the first restraint. This is because rho should be the
    // first parameter and have the same value for all restraints
    std::vector<double> custom_params;
    custom_params.resize(nparams);
    int atom0, atom1, atom2, atom3;

    ff->getTorsionParameters(0, atom0, atom1, atom2, atom3, custom_params);

    if (custom_params[0] == rho)
        // nothing to do - it is already equal to this value
        return;

    for (int i = 0; i < ntorsions; ++i)
    {
        ff->getTorsionParameters(i, atom0, atom1, atom2, atom3, custom_params);
        custom_params[0] = rho;
        ff->setTorsionParameters(i, atom0, atom1, atom2, atom3, custom_params);
    }

    ff->updateParametersInContext(context);
}

/** Update the parameters for a CustomBondForce for scale factor 'rho'
 *  in the passed context */
void _update_restraint_in_context(OpenMM::CustomBondForce *ff, double rho,
                                  OpenMM::Context &context)
{
    if (ff == 0)
        throw SireError::invalid_cast(QObject::tr(
                                          "Unable to cast the restraint force to an OpenMM::CustomBondForce, "
                                          "despite it reporting that is was an object of this type..."),
                                      CODELOC);

    const int nbonds = ff->getNumBonds();

    if (nbonds == 0)
        // nothing to update
        return;

    const int nparams = ff->getNumPerBondParameters();

    if (nparams == 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "Unable to set 'rho' for this restraint as it has no custom parameters!"),
                                            CODELOC);

    // we set the first parameter - we can see what the current value
    // is from the first restraint. This is because rho should be the
    // first parameter and have the same value for all restraints
    std::vector<double> custom_params;
    custom_params.resize(nparams);
    int atom0, atom1;

    ff->getBondParameters(0, atom0, atom1, custom_params);

    if (custom_params[0] == rho)
        // nothing to do - it is already equal to this value
        return;

    for (int i = 0; i < nbonds; ++i)
    {
        ff->getBondParameters(i, atom0, atom1, custom_params);
        custom_params[0] = rho;
        ff->setBondParameters(i, atom0, atom1, custom_params);
    }

    ff->updateParametersInContext(context);
}

/** Update the parameters for a CustomCVForce for scale factor 'rho'
 *  in the passed context */
void _update_restraint_in_context(OpenMM::CustomCVForce *ff, double rho,
                                  OpenMM::Context &context)
{
    if (ff == 0)
        throw SireError::invalid_cast(QObject::tr(
                                          "Unable to cast the restraint force to an OpenMM::CustomCVForce, "
                                          "despite it reporting that is was an object of this type..."),
                                      CODELOC);

    const int nparams = ff->getNumGlobalParameters();

    if (nparams == 0)
        throw SireError::incompatible_error(QObject::tr(
                                                "Unable to set 'rho' for this restraint as it has no custom parameters!"),
                                            CODELOC);

    // Find the name of the alchemical parameter (first global parameter)
    auto rho_name = ff->getGlobalParameterName(0);

    // First global param corresponds to rho.
    double current_rho = context.getParameter(rho_name);
    if (current_rho == rho)
        return;

    // Update the value of rho
    context.setParameter(rho_name, rho);

    ff->updateParametersInContext(context);
}

/** Internal function used to update the restraint force to use the
 *  supplied value of rho in the passed context */
void LambdaLever::updateRestraintInContext(OpenMM::Force &ff, double rho,
                                           OpenMM::Context &context) const
{
    // what is the type of this force...?
    const auto ff_type = ff.getName();

    if (ff_type == "BondRestraintForce" or
        ff_type == "PositionalRestraintForce" or
        ff_type == "MorsePotentialRestraintForce" or
        ff_type == "InverseBondRestraintForce" or
        ff_type == "FlatBottomBondRestraintForce")
    {
        _update_restraint_in_context(
            dynamic_cast<OpenMM::CustomBondForce *>(&ff),
            rho, context);
    }
    else if (ff_type == "AngleRestraintForce")
    {
        _update_restraint_in_context(
            dynamic_cast<OpenMM::CustomAngleForce *>(&ff),
            rho, context);
    }
    else if (ff_type == "TorsionRestraintForce")
    {
        _update_restraint_in_context(
            dynamic_cast<OpenMM::CustomTorsionForce *>(&ff),
            rho, context);
    }
    else if (ff_type == "CustomCompoundBondForce")
    {
        _update_restraint_in_context(
            dynamic_cast<OpenMM::CustomCompoundBondForce *>(&ff),
            rho, context);
    }
    else if (ff_type == "BoreschRestraintForce")
    {
        _update_restraint_in_context(
            dynamic_cast<OpenMM::CustomCompoundBondForce *>(&ff),
            rho, context);
    }
    else if (ff_type == "RMSDRestraintForce")
    {
        _update_restraint_in_context(
            dynamic_cast<OpenMM::CustomCVForce *>(&ff),
            rho, context);
    }
    else
    {
        throw SireError::unknown_type(QObject::tr(
                                          "Unable to update the restraints for the passed force as it has "
                                          "an unknown type (%1). We currently only support a limited number "
                                          "of force types, e.g. BondRestraintForce etc")
                                          .arg(QString::fromStdString(ff_type)),
                                      CODELOC);
    }
}

/** Set the index of the force called 'force' in the OpenMM System.
 *  There can only be one force with this name. Attempts to add
 *  a duplicate will cause an error to be raised.
 */
void LambdaLever::setForceIndex(const QString &force,
                                int index)
{
    if (index < 0)
        throw SireError::invalid_index(QObject::tr(
                                           "This looks like an invalid index for force '%1' : %2")
                                           .arg(force)
                                           .arg(index),
                                       CODELOC);

    this->name_to_ffidx.insert(force, index);
    this->lambda_schedule.addForce(force);
}

/** Set the index of a force that is driven by the levers of another force,
 *  so isn't added to the schedule.
 */
void LambdaLever::setDependentForceIndex(const QString &force, int index)
{
    if (index < 0)
        throw SireError::invalid_index(QObject::tr(
                                           "This looks like an invalid index for force '%1' : %2")
                                           .arg(force)
                                           .arg(index),
                                       CODELOC);

    this->name_to_ffidx.insert(force, index);
}

/** Forget the force at 'index' after it has been removed from the System,
 *  shifting the indices of all later forces down by one.
 */
void LambdaLever::removeForceIndex(int index)
{
    for (auto it = name_to_ffidx.begin(); it != name_to_ffidx.end();)
    {
        if (it.value() == index)
        {
            it = name_to_ffidx.erase(it);
            continue;
        }

        if (it.value() > index)
            it.value() -= 1;

        ++it;
    }

    for (auto it = name_to_restraintidx.begin(); it != name_to_restraintidx.end();)
    {
        if (it.value() == index)
        {
            it = name_to_restraintidx.erase(it);
            continue;
        }

        if (it.value() > index)
            it.value() -= 1;

        ++it;
    }
}

/** Add the index of a restraint force called 'restraint' in the
 *  OpenMM System. There can be multiple restraint forces with
 *  the same name
 */
void LambdaLever::addRestraintIndex(const QString &restraint,
                                    int index)
{
    this->name_to_restraintidx.insertMulti(restraint, index);
}

/** Return the pointers to all of the forces from the passed System
 *  are restraints called 'restraint'. This returns an empty
 *  list if there are no restraints with this name */
QList<OpenMM::Force *> LambdaLever::getRestraints(const QString &name,
                                                  OpenMM::System &system) const
{
    QList<OpenMM::Force *> forces;

    const int num_forces = system.getNumForces();

    for (const auto &idx : this->name_to_restraintidx.values(name))
    {
        if (idx < 0 or idx >= num_forces)
        {
            throw SireError::invalid_key(QObject::tr(
                                             "The index for the Restraint Force called '%1', %2, is invalid for an "
                                             "OpenMM System which has %3 forces.")
                                             .arg(name)
                                             .arg(idx)
                                             .arg(num_forces),
                                         CODELOC);
        }

        forces.append(&(system.getForce(idx)));
    }

    return forces;
}

/** Add info for the passed perturbable OpenMMMolecule, returning
 *  its index in the list of perturbable molecules
 */
int LambdaLever::addPerturbableMolecule(const OpenMMMolecule &molecule,
                                        const QHash<QString, qint32> &starts,
                                        const PropertyMap &map)
{
    // should add in some sanity checks for these inputs
    this->perturbable_mols.append(PerturbableOpenMMMolecule(molecule, map));
    this->start_indices.append(starts);
    this->perturbable_maps.insert(molecule.number, molecule.perturtable_map);
    this->lambda_cache.clear();
    return this->perturbable_mols.count() - 1;
}

/** Set the exception indices for the perturbable molecule at
 *  index 'mol_idx'
 */
void LambdaLever::setExceptionIndicies(int mol_idx,
                                       const QString &name,
                                       const QVector<boost::tuple<int, int>> &exception_idxs)
{
    mol_idx = SireID::Index(mol_idx).map(this->perturbable_mols.count());
    this->perturbable_mols[mol_idx].setExceptionIndicies(name, exception_idxs);
}

/** Set the indicies of the ghost/ghost pairs for the perturbable
 *  molecule at index 'mol_idx'
 */
void LambdaLever::setGhostPairIndicies(int mol_idx,
                                       const QVector<boost::tuple<qint32, qint32>> &ghost_pair_idxs)
{
    mol_idx = SireID::Index(mol_idx).map(this->perturbable_mols.count());
    this->perturbable_mols[mol_idx].setGhostPairIndicies(ghost_pair_idxs);
}

/** Set the exceptions that need a reaction field correction for the
 *  perturbable molecule at index 'mol_idx'
 */
void LambdaLever::setRFExceptionIndicies(int mol_idx,
                                         const QVector<boost::tuple<qint32, qint32>> &rf_exception_idxs)
{
    mol_idx = SireID::Index(mol_idx).map(this->perturbable_mols.count());
    this->perturbable_mols[mol_idx].setRFExceptionIndicies(rf_exception_idxs);
}

/** Set the constraint indicies for the perturbable molecule at
 *  index 'mol_idx'
 */
void LambdaLever::setConstraintIndicies(int mol_idx, const QVector<qint32> &constraint_idxs)
{
    mol_idx = SireID::Index(mol_idx).map(this->perturbable_mols.count());

    this->perturbable_mols[mol_idx].setConstraintIndicies(constraint_idxs);
}

/** Set the indices of the NonbondedForce exceptions between QM atoms
 *  in different molecules
 */
void LambdaLever::setQMExceptionIndicies(const QVector<qint32> &exception_idxs)
{
    this->qm_exception_idxs = exception_idxs;
}

/** Return all of the property maps used to find the perturbable properties
 *  of the perturbable molecules. This is indexed by molecule number
 */
QHash<SireMol::MolNum, SireBase::PropertyMap> LambdaLever::getPerturbableMoleculeMaps() const
{
    return perturbable_maps;
}

LambdaSchedule LambdaLever::getSchedule() const
{
    return lambda_schedule;
}

void LambdaLever::setSchedule(const LambdaSchedule &sched)
{
    QStringList levers = lambda_schedule.getLevers();

    lambda_schedule = sched;

    for (const auto &lever : levers)
    {
        lambda_schedule.addLever(lever);
    }

    this->lambda_cache.clear();
}
