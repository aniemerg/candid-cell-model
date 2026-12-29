"""Optional cardiac NPPA induction. JBC PII S0021925819666135,
cardiac promoter reporter assays. GATA4 and HAND2 cooperate through
p300 recruitment with no required E-box on the reporter. Represent
the synergistic fraction only. Keep the intestinal GIP promoter off
in this context. PMC26981 supports extracellular cleavage by corin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l11_copii as coat
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_nppa import anp
from runs.contributions.l05_preprogip import GipSignalRemoval, site, active
from runs.contributions.l06_gip_expression import factor
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class GataSite(PromoterBinding):
    source = "Use AFP chromatin gating for one GATA4 site per NPPA promoter equivalent."


class CofactorCapture(Component):
    source = (
        "Assume one HAND2 then one p300 per promoter. Borrow AUTS2 "
        "1 T unit-input capture and 2 T residence at both steps. "
        "No change in intrinsic DNA affinity or extra acetylation flux."
    )
    partner: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * partner * scaffold,
                 per_cycle=[move(1, scaffold, joint), spend(1, partner)])
    release = cycle(rate=off * joint, per_cycle=[move(1, joint, scaffold), form(1, partner)])


class NppaOutput(MNTTemplate):
    source = "Borrow 0.001 U background locus weight, rapid export and targeting as in GIP."


class CorinCleavage(Component):
    source = (
        "Assume 1 T cleavage at unit active surface corin. Pool "
        "granule sorting and secretion in the 2 T COPII delivery "
        "delay after Golgi arrival. One ANP per secreted precursor."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * precursor,
                   per_cycle=[move(1, precursor, mature), form(1, fragment)], publish_extent=True)


hand, vacant, bound, pair, induced = (
    cell.stock(nucleus, name, U) for name in (
        "hand2", "nppa_promoter", "nppa_gata4", "nppa_gata4_hand2", "nppa_gata4_hand2_p300",
    )
)
message, inactive, engaged, cargo, occupied, signal, er, loaded, outbound, golgi, outside, corin, nt = (
    cell.stock(cytosol, "nppa_" + name, U) for name in (
        "mrna", "inactive_mrna", "ribosomes", "targeted_preproanp", "sec61", "signal", "er_proanp",
        "loaded", "outbound", "golgi", "outside_proanp", "active_surface_corin", "nt_proanp",
    )
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=factor).named("gata4_access"),
    RemodelerAccess(pool=bound).named("nppa_gata4_access"),
    RemodelerAccess(pool=pair).named("nppa_hand2_access"),
    # Free HAND2 is requested by the NPPA capture below and by the RUNX2
    # sequestration of l07_hand2_runx2, added for R-HSA-9007816 following
    # PMID 19144722, where Hand proteins bind RUNX2 and suppress its DNA
    # binding without needing bHLH dimerization. Its one allocation policy
    # belongs here, with its declaration and start.
    RemodelerAccess(pool=hand).named("free_hand2_access"),
    GataSite(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    CofactorCapture(partner=hand, scaffold=bound, joint=pair).named("nppa_hand2_capture"),
    CofactorCapture(partner=p300, scaffold=pair, joint=induced).named("nppa_p300_capture"),
    NppaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=induced, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("nppa_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("nppa"),
    GipSignalRemoval(cargo=cargo, channel=site, occupied=occupied, enzyme=active,
                     processed=er, signal=signal).named("nppa_signal_removal"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("nppa_budding"),
    coat.SurfaceDelivery(arrived=golgi, exposed=outside).named("proanp_secretion"),
    CorinCleavage(enzyme=corin, precursor=outside, mature=anp, fragment=nt),
    synthesis(corin, 0 * U / T, source="Conditional active surface corin delivery."),
    degradation(corin, 0.1 / T, source="Assume 10 T surface lifetime like NPR1."),
)
# Compare NPR1 output with matched GATA4 and varying HAND2. Count
# p300 in induced and one NT fragment per new ANP, including bound ANP.
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    hand, bound, pair, induced, message, inactive, engaged, cargo, occupied,
    signal, er, loaded, outbound, golgi, outside, corin, nt,
)}
start[vacant] = 0.001 * U
