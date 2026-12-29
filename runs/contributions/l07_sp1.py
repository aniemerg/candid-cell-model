"""Epithelial CDH1 and PDGFA draw on one available nuclear Sp1 pool.

R-HSA-9764791 and PMID 34727382 support Sp1 promoter binding and
positive expression in human lung epithelium. Restrict this interaction
to the competent context. Compare competence 0 and 1 with the same
0.001 U initial free Sp1 and no replenishment. Follow the redistribution
across CDH1, PDGFA and free Sp1 plus free-factor loss. Occupancy feeds
the existing CDH1 RNA export route and can limit PDGFA translation
indirectly in the illustrative overlapping context. Preserve basal
transcription for other contexts. Do not infer universal Sp1 dependence.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CadherinSp1(Component):
    source = (
        "R-HSA-9764791. One effective footprint per accessible promoter, "
        "exclusive with alternative states. Borrow PDGFA association "
        "and release rates. Competence scales encounter probability."
    )
    factor: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    competence = parameter(0, within=(0, 1))
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=competence * association * factor * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, factor), spend(1, vacant), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound, per_cycle=[spend(1, bound), form(1, factor), form(1, vacant)],
    )


class Sp1Output(OccupiedCadherin):
    source = "PMID 34727382. Borrow the illustrative ARID1A occupied weight."


bound = cell.stock(nucleus, "cdh1_sp1", U)
start: dict[Stock, Quantity] = {bound: 0 * U}
binding = CadherinSp1(
    factor=sp1, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed,
)
output = Sp1Output(
    bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna,
)
supply = pt.synthesis(sp1, 0 * U / T, source="Default to the existing finite Sp1 pulse.")
parts: tuple[Component, ...] = (
    binding, output, supply,
    pt.degradation(sp1, 0.1 / T, source="Borrow MNT free lifetime of 10 T."),
    RemodelerAccess(pool=sp1).named("available_sp1_access"),
)
