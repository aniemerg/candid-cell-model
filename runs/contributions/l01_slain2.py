"""PMID 21646404, interphase SLAIN2 interactions with plus-end
proteins and increased ch-TOG accumulation. Model the CLASP1-positive
fraction of the network. Compare soluble tubulin and IFT74 loading
at fixed CKAP5 while varying SLAIN2. Count engaged once toward each
factor. Each addition transfers one dimer to the existing polymer.
No distinct de novo nucleation event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ckap5 import ckap5, soluble, polymer
from runs.contributions.l01_clasp1 import protected
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlainPolymerase(Component):
    source = (
        "Read CLASP1-occupied tips as a permissive localization cue "
        "with EB and CLIP implicit and 1 U midpoint, no direct CLASP1 "
        "stoichiometry inferred. Borrow CKAP5 1/(U T) capture for "
        "1:1 recruitment and repeated additions without soluble "
        "intermediate escape. Assume 2 T residence and buffered GTP."
    )
    factor: Stock = reads_amount(U)
    cue: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * enzyme * factor * cue / (1 * U + cue),
                    per_cycle=[move(1, enzyme, engaged), spend(1, factor)])
    depart = cycle(rate=off * engaged, per_cycle=[move(1, engaged, enzyme), form(1, factor)])
    extend = flow(source=dimer, target=lattice, rate=activity * engaged * dimer, publish_total=True)


factor = cell.stock(cytosol, "interphase_slain2", U)
engaged = cell.stock(cytosol, "tip_slain2_ckap5", U)
parts: tuple[Component, ...] = (
    SlainPolymerase(factor=factor, cue=protected, enzyme=ckap5, engaged=engaged,
                    dimer=soluble, lattice=polymer),
    # l01_clip1_slain2 draws the same free SLAIN2 at CLIP-170 ends.
    Access(pool=factor).named("interphase_slain2_access"),
)
start: dict[Stock, Quantity] = {factor: 0 * U, engaged: 0 * U}
