"""Rab5-dependent clearance of PI4P entering endosomes from the surface.

Compare pit PI3KC2alpha and PI4KA turnover with active Sac2 absent or
present. Count both endosomal lipid forms plus surface PI and PI4P.
Each return after Sac2 action has released one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l11_pip4k2b import ocrl
from runs.contributions.l08_mcc import early
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_scp2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SacTwo(Component):
    source = (
        "Q9Y2H2 RHEA:55652 PMID 25869668 Rab5-dependent recruitment "
        "and PI4P hydrolysis on endocytic membranes. Approximate a "
        "finite pulse of nascent carriers by Rab5-positive patches "
        "as in MCC. Assume rapid recruitment with 1 U half response, "
        "PI4P entry and bulk PI recycling at the 0.5/T slow TFRC "
        "scale and unit hydrolysis as for OCRL. Water buffered. "
        "Early PI is drawn by recycling and by l11_pik3c3 "
        "rephosphorylation. Assume 2/T proportional access, binding "
        "only above that demand."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    source_lipid: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(0.5 / (U * T), nonnegative=True)
    affinity = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cleared, capacity=ceiling * cleared, grant=proportional)
    uptake = flow(source=source_lipid, target=internal, rate=entry * carrier * source_lipid)
    hydrolyze = cycle(rate=activity * enzyme * internal * carrier / (affinity + carrier),
                      per_cycle=[move(1, internal, cleared), form(1, pi)], publish_extent=True)
    recycle = flow(source=cleared, target=returned, rate=transit * cleared, publish_total=True)


class OcrlEntry(Component):
    source = (
        "R-HSA-8849969 revisited using PMID 25869668. Endocytic "
        "Sac2 specifically removes the 4-phosphate of PI4P. Model "
        "the proposed preceding 5-cleavage by associated OCRL. "
        "Borrow SacTwo recruitment and entry scales for residual "
        "surface PI(4,5)P2 entering Rab5 carriers, assume free OCRL "
        "rapidly samples both stages. Water buffered."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    uptake = flow(source=outer, target=inside, rate=entry * carrier * outer)
    trim = cycle(rate=activity * enzyme * inside * carrier / (1 * U + carrier),
                 per_cycle=[move(1, inside, four), form(1, pi)], publish_extent=True)


residual = cell.stock(cytosol, "early_endosomal_pi45p2", U)
enzyme, internal, cleared = (
    cell.stock(cytosol, name, U) for name in
    ("recruitable_active_sac2", "early_endosomal_pi4p", "early_endosomal_pi")
)
parts: tuple[Component, ...] = (
    OcrlEntry(carrier=early, enzyme=ocrl, outer=pip2, inside=residual, four=internal, pi=phosphate_c),
    SacTwo(carrier=early, enzyme=enzyme, source_lipid=pm_pi4p, internal=internal,
           cleared=cleared, returned=surface, pi=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Optional Sac2 pulse."),
    degradation(enzyme, 0.05 / T, source="Borrow endosomal lipid enzyme 20 T lifetime."),
    # Free OCRL here and PHETA1-bound OCRL (l01b_pheta1_ocrl) both hydrolyze this pool.
    Access(pool=residual).named("early_endosomal_pi45p2_access"),
)
start: dict[Stock, Quantity] = {residual: 0 * U, enzyme: 0 * U, internal: 0 * U, cleared: 0 * U}

