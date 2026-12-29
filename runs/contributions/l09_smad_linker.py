"""R-HSA-2176502, PMID 19917253. Restrict to promoter-free
activated nuclear complexes. Assume the mediator kinase module
supplies CDK8 activity. Pool rapid dissociation and cytosolic
exposure after linker marking. Return one SMAD4 per complex.
Respect the l07_rbpms 1:1 reporter versus l07_smad7_pai 2:1
stoichiometry. Each departing R-SMAD retains terminal marks plus
one linker phosphate through disposal. Compare PPM1A recovery
and SERPINE1 occupancy as free NEDD4L varies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_med12 import ckm
from runs.contributions.l02_ranbp3 import imported, smad4
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l09_nedd4l import ligase, donor
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_erad import Delivery
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinkerMark(Component):
    source = (
        "Assume unit kinase turnover 1/T at 1 U ATP. One ATP for "
        "SMAD2 T220, two for paired SMAD3 T179, with twice the "
        "mean marking time for paired transfer at matched inputs."
    )
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    common: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark2 = cycle(rate=activity * kinase * pair * atp,
                  per_cycle=[move(1, pair, common), form(1, two), move(1, atp, adp)], publish_extent=True)
    mark3 = cycle(rate=0.5 * activity * kinase * trimer * atp,
                  per_cycle=[move(1, trimer, common), form(2, three), move(2, atp, adp)], publish_extent=True)


class LinkerRecognition(Recognition):
    source = (
        "Assume 1 T unit docking and transfer with 2 T escape as for "
        "FEM1A. Lump HECT chemistry in one donor package per monomer."
    )


two = cell.stock(cytosol, "activated_smad2_pt220", U)
three = cell.stock(cytosol, "activated_smad3_pt179", U)
steps = [LinkerMark(kinase=ckm, pair=imported, trimer=trimer, common=smad4,
                    two=two, three=three, atp=atp_c, adp=adp_c)]
start: dict[Stock, Quantity] = {two: 0 * U, three: 0 * U}
for key, client in (("smad2", two), ("smad3", three)):
    held, tagged, busy, products = states = tuple(cell.stock(cytosol, prefix + key, U) for prefix in (
        "nedd4l_bound_", "nedd4l_tagged_", "proteasome_linker_", "retired_linker_"))
    start.update(dict.fromkeys(states, 0 * U))
    steps.extend((
        Access(pool=held).named("nedd4l_held_" + key),
        LinkerRecognition(free=ligase, client=client, complexed=held, donor=donor, tagged=tagged).named("nedd4l_" + key),
        Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_linker_" + key),
        Process(bound=busy, free=free, products=products).named("process_linker_" + key),
    ))
parts: tuple[Component, ...] = tuple(steps)
