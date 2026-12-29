"""P04114 and Q5JRA6. Resolve the full-length apoB branch.

PMID 27138255 supports TANGO1 and TALI recruitment of bulky apoB
particles. Select a hepatic comparison using l04_apob.b100 as a
supplied full-length chain with intestinal translation off. Use a
separate pre-VLDL lipid allotment after initial lipidation. Assume
MTP permissive, one apoB100 per particle. As in l11_tali, hypothesis
of TALI:TANGO1 handoff to SURF4, SAR1B and one effective COPII slot.

Compare apoB100 secretion and coat availability at matched full-length
protein with varying TANGO1. Every particle from ER to outside retains
one allotment and one chain. Selected also holds one TALI:TANGO1 pair.
Loaded holds coat, SURF4 and SAR1B-GTP until uncoating returns all
three with GDP on SAR1B and one free phosphate. No lipid composition
or active fraction derived from total hepatic copies.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, flow, form, move, reads_amount, spend
from runs.contributions import l11_sar1b as export
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l04_apob import ParticleSupply, b100
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l11_tali import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FullLengthSelection(TransContact):
    source = "Borrow TALI selection 1/(U T) and 2 T residence before commitment."


class ParticleHandoff(Component):
    source = "Use the shared apoB48 effective packaging, uncoating and transit rates for apoB100."
    selected: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    surf: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    package = cycle(rate=export.route.capture * selected * surf * active * coat,
                    per_cycle=[move(1, selected, loaded), form(1, receptor), spend(1, surf),
                               spend(1, active), spend(1, coat)])
    release = cycle(rate=export.route.hydrolysis * loaded,
                    per_cycle=[move(1, loaded, outbound), form(1, surf), form(1, coat),
                               form(1, resting), form(1, pi)])
    transit = flow(source=outbound, target=golgi, rate=export.route.transit * outbound)


lipid, particle, selected, loaded, outbound, golgi, outside = states = tuple(
    cell.stock(cytosol, "apob100_" + state, U) for state in (
        "hepatic_lipid_allotment", "pre_vldl", "tali_tango1", "surf4_sar1b_coat",
        "outbound", "golgi", "secreted_vldl",
    )
)
parts: tuple[Component, ...] = (
    ParticleSupply(lipid=lipid, protein=b100, particle=particle).named("apob100_pack"),
    FullLengthSelection(receptor=pair, sites=particle, occupied=selected),
    Access(pool=selected).named("apob100_selected_access"),
    ParticleHandoff(selected=selected, receptor=pair, surf=export.site, active=export.active,
                    coat=export.free, loaded=loaded, resting=export.resting, pi=export.phosphate_c,
                    outbound=outbound, golgi=golgi),
    SurfaceDelivery(arrived=golgi, exposed=outside).named("apob100_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
