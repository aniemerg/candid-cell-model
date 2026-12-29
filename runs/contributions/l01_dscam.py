"""Netrin-dependent recovery of a dephosphorylated PAK1 cohort.

O60469, PMID 19196994 reports cell surface netrin-1 association and
PAK1 phosphorylation with DSCAM in transfected cells without DCC.
Assume recovery of the l10_ppm1f competence mark through an indirect
relay. Other PAK1 inputs still govern downstream access. Compare
shootin1 recruitment with fixed CDC42-GTP, PPM1F and initial PAK1
as netrin varies. Count occupied once in each binding partner and
both kinase states plus retirements toward total PAK1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_ppm1f import pak, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NetrinRelay(Component):
    source = (
        "Assume one extracellular NTN1 per effective surface DSCAM "
        "site, 1 T capture at unit input and 2 T residence. Lump "
        "intermediate signaling and PAK1 phosphorylation into one "
        "ATP transfer matching PPM1F reset at unit inputs. No direct "
        "catalysis by DSCAM implied."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    relay = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=bind * receptor * ligand,
                    per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    recover = cycle(rate=relay * occupied * resting * atp,
                    per_cycle=[move(1, resting, competent), move(1, atp, adp)], publish_extent=True)


ligand = cell.stock(cytosol, "outside_ntn1", U)
receptor = cell.stock(cytosol, "surface_dscam", U)
occupied = cell.stock(cytosol, "dscam_ntn1", U)
parts: tuple[Component, ...] = (
    Access(pool=resting).named("resting_pak1_access"),
    # Ligand release here and UNC5C pairing in l12b_dscam_unc5c both draw on it.
    Access(pool=occupied).named("dscam_ntn1_access"),
    NetrinRelay(ligand=ligand, receptor=receptor, occupied=occupied,
                resting=resting, competent=pak, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {ligand: 0 * U, receptor: 0 * U, occupied: 0 * U}
