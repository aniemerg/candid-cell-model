"""Alternative BRF1 phosphoforms share the RNA and decapping machinery.

R-HSA-450490 specifies active p-T308,S473-AKT1 in cytosol and a
Ser92/Ser203 product. Human turnover and association studies (PMIDs
17030608 and 15538381) motivate preserved substrate binding and reduced
decay competence. Keep the diphosphorylated form separate for subsequent
14-3-3 recognition. Both kinases compete for the same unmodified
ZFP36L1-bound RNA. Exclude sequential cross-phosphorylation here.

Use the MK2 branch's synthetic downstream delay and binding kinetics
as placeholders. Assume 1 T modification at unit kinase and ATP, with
the second phosphate transferred rapidly. Track only a supplied pool
of active kinase, without a constitutive upstream activation signal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_brf1_binding as binding, l04_brf1_decay as basal
from runs.contributions import l04_brf1_mk2 as mk2, l04_dcp2 as decay
from runs.contributions import l04_pnrc2 as adaptor, l05_cap as cap, l10_exchange as energy
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AKTResponse(Component):
    source = "R-HSA-450490. Two ATP per complete modification, enzyme retained."
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[spend(1, substrate), spend(2, atp), form(1, modified), form(2, adp)],
        publish_extent=True,
    )


class AKTHandoff(mk2.ModifiedHandoff):
    source = "R-HSA-450490. A diphosphorylated adaptor can still recruit DCP1A."


active = cell.stock(cytosol, "active_akt1_t308_s473", U)
# The same doubly phosphorylated kinase inside the nucleus. l11_akt_nuclear moves it both
# ways. Nuclear clients (TTC3, CLK2 with B56 beta, SOX2, CBY1, METTL1) read this cohort.
nuclear_active = cell.stock(nucleus, "active_akt1_t308_s473", U)
free = cell.stock(cytosol, "diphospho_zfp36l1", U)
bound = cell.stock(cytosol, "diphospho_zfp36l1_message", U)
docked = cell.stock(cytosol, "diphospho_zfp36l1_dcp1a_message", U)
parts: tuple[Component, ...] = (
    AKTResponse(kinase=active, substrate=basal.bound, modified=bound, atp=energy.atp_c, adp=energy.adp_c),
    binding.AREBinding(cap=binding.message, partner=free, occupied=bound).named("akt_brf1_binding"),
    cap.CapAccess(cap=bound).named("akt_brf1_access"),
    AKTHandoff(bound=bound, factor=free, adaptor=adaptor.dcp1a, docked=docked,
               enzyme=decay.dcp2, body=decay.are_body, cap=decay.cap),
    synthesis(active, 0 * U / T, source="No active kinase influx for the reference pulse."),
    degradation(active, 0.1 / T, source="Borrow the 10 T active MK2 lifetime."),
    # Loss, nuclear import and cytosolic binding partners all draw on the cytosolic cohort.
    Access(pool=active).named("cytosolic_active_akt1_access"),
)
start: dict[Stock, Quantity] = {active: 0 * U, nuclear_active: 0 * U, free: 0 * U, bound: 0 * U, docked: 0 * U}
