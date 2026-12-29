"""UPF-Q15382-Q9UBS0. mTORC1 with RHEB-GTP makes active S6K2.

PMID 12087098 (Park et al. 2002, serum-stimulated cells): S6K2
activation needs mTOR kinase activity and amino acids. PMID 29236692
(Yang et al. 2017, purified mTORC1, read at PMC5750076): RHEB-GTPgS
raises the kcat of S6K1 367-404 phosphorylation from 0.09/s to 2.9/s
and leaves its KM unchanged.

l06_s6k2 had only an optional pulse of already active S6K2. Here a
resting S6K2 pool is phosphorylated by surface mTORC1 at a rate that
rises with loaded RHEB, and a phosphatase returns it. Active S6K2
then feeds eIF4B in l06_s6k2 and 40S RPS6 in l06_s6k2_rps6. Compare
TSC input at fixed S6K2 and follow both extents. Loading eIF4B or S6
now depends on RHEB. Count S6K2 as resting, active or 40S-bound, with
one phosphate on each of the last two.

This changes the default cell, which now holds 0.15 U resting S6K2.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_gator import active as mtorc1
from runs.contributions.l06_s6k2 import active
from runs.contributions.l09_glmn_met import glmn
from runs.contributions.l09_rheb import loaded
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhebDrivenActivation(Component):
    source = (
        "Measured, PMID 29236692: kcat 2.9/s with RHEB-GTPgS against "
        "0.09/s without, on an S6K1 peptide. Borrow that 0.031 ratio "
        "for S6K2. Assumed: 1/(U U T) at unit mTORC1, ATP and fully "
        "loaded RHEB, the S6K1 scale of l05_bdnf_s6, and loaded RHEB "
        "over a 1 U cohort as in l09_rheb. That module already gates "
        "mTORC1 arrival by RHEB, so this term covers complexes still "
        "on the surface after RHEB unloads. One phosphate stands for "
        "the activating sites, with PI3K-side priming permissive. "
        "Dephosphorylation borrows the 0.5/T of l09_raptor. The "
        "nuclear share of S6K2 (PMID 12087098) is pooled here."
    )
    kinase: Stock = reads_amount(U)
    rheb: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Q92990, PMID 11571281 (Grisendi et al. 2001, J Biol Chem, human
    # cells and binding assays): FAP68, the protein GLMN, binds the
    # inactive HGF receptor, is released when the receptor is
    # phosphorylated, and free FAP68 stimulates p70S6K, while the
    # nonphosphorylated receptor prevents that stimulation. The cytosolic
    # pool and its sequestration on free surface MET are in l09_glmn_met;
    # only its free form is read here. The paper used p70S6K, which is
    # S6K1, so applying it to the S6K2 cohort of this cell is a paralog
    # substitution, as the RHEB ratio above already is. No rate is
    # reported: assume at most a twofold gain with half occupancy at
    # 0.15 U, the resting cohort, and no ATP charge of its own, as for
    # the other facilitators in this cell.
    stimulator: Stock = reads_amount(U)
    stimulator_half = parameter(0.15 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    without_rheb = parameter(0.031, within=(0, 1))
    reset = parameter(0.5 / T, nonnegative=True)
    _tuned = without_rheb + (1 - without_rheb) * rheb / (1 * U)
    _gain = 1 + stimulator / (stimulator_half + stimulator)
    activate = cycle(rate=activity * kinase * _tuned * resting * atp * _gain,
                     per_cycle=[move(1, resting, active), move(1, atp, adp)], publish_extent=True)
    inactivate = cycle(rate=reset * active,
                       per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


# Active S6K2 keeps its loss in l06_s6k2 and its policy in l06_s6k2_rps6.
resting = cell.stock(cytosol, "resting_rps6kb2", U)
parts: tuple[Component, ...] = (
    RhebDrivenActivation(kinase=mtorc1, rheb=loaded, resting=resting, active=active,
                         stimulator=glmn, atp=atp_c, adp=adp_c,
                         pi=phosphate_c).named("l09_rheb_mtorc1_s6k2"),
    Access(pool=resting).named("resting_rps6kb2_access"),
    synthesis(resting, 0.015 * U / T, source="Assume supply that balances a 0.15 U cohort."),
    degradation(resting, 0.1 / T, source="Borrow the 10 T active S6K2 lifetime."),
)
# PMID 35579278 hepatocyte medians: S6K2 1.2e4 and RHEB 8.2e4 copies per cell.
# Scaling the 1 U RHEB cohort by their ratio gives 0.15 U.
start: dict[Stock, Quantity] = {resting: 0.15 * U}
