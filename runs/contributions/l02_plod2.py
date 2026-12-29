"""Preserve telopeptide identity from ER modification to LOX access.

O00469 RHEA:16569 and PMID 27298363 support FKBP65-assisted active
LH2 dimers and type I procollagen telopeptide hydroxylation. Follow
one terminal site per trimer-equivalent independently of helical
glycosylation. Compete with maturation of the unmodified substrate,
parallel its COPII and extracellular processing, then feed the existing
hydroxyallysine route. Use l02_fkbp10 topology throughout.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l02_fkbp10 as proc, l11_copii as coat
from runs.contributions.l01_pcolce2 import bmp1, pcpe, fragment
from runs.contributions.l02_adamts2 import pn_hyl
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TerminalHydroxylation(Component):
    source = (
        "Assume iron-loaded LH2B monomers, effective FKBP65-dependent "
        "assembly balancing 0.05/T dimer loss at unit inputs. Borrow "
        "LH1 1 U keto acid half-response, rapid ER cosubstrate exchange "
        "and 0.5/T unit hazard. Allow both unit demands alongside loss. "
        "Ascorbate maintenance buffered."
    )
    monomer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    assembly = parameter(0.05 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    monomer_access = share(monomer, capacity=limit * monomer, grant=proportional)
    substrate_access = share(substrate, capacity=limit * substrate, grant=proportional)
    assemble = cycle(rate=assembly * helper * monomer * monomer,
                     per_cycle=[spend(2, monomer), form(1, active)])
    modify = cycle(rate=activity * active * substrate * oxygen * acid / (half + acid),
                   per_cycle=[move(1, substrate, product), move(1, acid, succinate),
                              spend(1, oxygen), form(1, gas)], publish_extent=True)


class ModifiedCleavage(Component):
    source = (
        "Match l01_pcolce2 PCPE2 exchange and cleavage on modified "
        "procollagen. Its existing free pools already account for BMP1 "
        "inhibition. Pass pN-collagen to ADAMTS2 before LOX access."
    )
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pcpe: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    decorate = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    enhancement = parameter(2, nonnegative=True)
    limit = parameter(4 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    bound_access = share(bound, capacity=limit * bound, grant=proportional)
    bind = cycle(rate=decorate * pcpe * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, pcpe)])
    depart = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, substrate), form(1, pcpe)])
    cleave = cycle(rate=activity * enzyme * substrate,
                   per_cycle=[move(1, substrate, product), form(1, fragment)])
    assisted = cycle(rate=enhancement * activity * enzyme * bound,
                     per_cycle=[move(1, bound, product), form(1, fragment), form(1, pcpe)])


monomer = cell.stock(cytosol, "er_lh2b_monomer", U)
active = cell.stock(cytosol, "er_active_lh2b_dimer", U)
immature, ready, loaded, outbound, golgi, secreted, decorated = stages = tuple(
    cell.stock(cytosol, "procollagen_i_tip_hyl_" + stage, U)
    for stage in ("immature", "ready", "loaded", "outbound", "golgi", "secreted", "pcpe2")
)
route = TerminalHydroxylation(monomer=monomer, active=active, helper=proc.enzyme,
                              substrate=proc.immature, product=immature, acid=keto,
                              oxygen=oxygen, succinate=succinate, gas=gas)
processing = proc.ProcollagenReadiness(enzyme=proc.enzyme, immature=immature, ready=ready,
                                      golgi=golgi, secreted=secreted).named("tip_hyl_readiness")
transport = coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("tip_hyl_export")
cleavage = ModifiedCleavage(substrate=secreted, bound=decorated, pcpe=pcpe,
                            enzyme=bmp1, product=pn_hyl, fragment=fragment)
# PMID 29449567 row 7278 hepatocyte gene-level half-lives 19.97,
# 19.93 h cannot distinguish forms or establish a mapping to T.
parts: tuple[Component, ...] = (
    route, processing, transport, cleavage,
    synthesis(monomer, 0.15 * U / T, source="Balance unit pools counting two monomers per dimer."),
    degradation(monomer, 0.05 / T, source="Borrow LH1 illustrative 20 T lifetime."),
    degradation(active, 0.05 / T, source="Assume same lifetime after assembly."),
)
# At fixed immature chains, pro-LOX and PCPE2 vary dimer abundance.
# Compare both LOX oxidation extents. Modified trimer balance includes
# stages, pN intermediates, tip, occupied LOX, hydroxyallysine and linked product. Include
# decorated in PCPE2 totals, loaded and outbound per coat accounting.
start: dict[Stock, Quantity] = {monomer: 1 * U, active: 1 * U, **{s: 0 * U for s in stages}}
