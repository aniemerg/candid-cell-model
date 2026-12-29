"""An epithelial AP-2alpha dimer recruits available RB1 to CDH1.

R-HSA-9768288 gives 2 TFAP2A, 1 RB1 and 1 promoter per occupied set.
PMIDs 9632747 and 18593909 support epithelial promoter activation.
Compare 0 vs 0.1 U/T AP-2alpha supply with the E2F3 cohort present.
Each induced footprint removes one available RB1 from E2F masking
and one vacant CDH1 site from the shared competing footprints. Reuse
the hypothetical twofold occupied weight for comparison. New RNA
enters the l05_mir10b export and targeting route. Bound and dimeric
factor must dissociate before turnover. Count two monomer equivalents
in either state.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_e2f import rb1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class AP2Footprint(Component):
    source = (
        "R-HSA-9768288. Assume reversible dimerization then lump RB1 and "
        "promoter recruitment without implying binding order. At 1 U per "
        "reactant borrow the 1/T encounter and 0.5/T release from l07_e2f. "
        "Dimer association absorbs the identical-reactant symmetry factor."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    rb: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    pair = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=pair * free * free, per_cycle=[spend(2, free), form(1, dimer)],
    )
    split = cycle(
        rate=release * dimer, per_cycle=[spend(1, dimer), form(2, free)],
    )
    bind = cycle(
        rate=recruit * dimer * rb * ac.recruitable.of(site, opened, closed),
        per_cycle=[spend(1, dimer), spend(1, rb), spend(1, site), form(1, occupied)],
    )
    leave = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, site), form(1, rb), form(1, dimer)],
    )


class AP2Output(OccupiedCadherin):
    source = "PMID 9632747. Assume the same promoter weight as ARID1A occupancy."


free = cell.stock(nucleus, "free_tfap2a", U)
dimer = cell.stock(nucleus, "tfap2a_homodimer", U)
bound = cell.stock(nucleus, "rb1_tfap2a_cdh1", U)
start: dict[Stock, Quantity] = {free: 0 * U, dimer: 0 * U, bound: 0 * U}
supply = pt.synthesis(free, 0 * U / T, source="Optional epithelial AP-2alpha supply.")
occupancy = AP2Footprint(
    free=free, dimer=dimer, rb=rb1, site=cdh.vacant, opened=ac.opened, closed=ac.closed,
    occupied=bound,
)
output = AP2Output(
    bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna,
)
parts: tuple[Component, ...] = (
    occupancy, output, supply,
    pt.degradation(free, 0.1 / T, source="Borrow MNT's illustrative 10 T free lifetime."),
    RemodelerAccess(pool=free).named("tfap2a_monomer_access"),
    RemodelerAccess(pool=dimer).named("tfap2a_dimer_access"),
    RemodelerAccess(pool=rb1).named("available_rb1_access"),
)
