"""Glucose and fatty acid send acetylated OTUD3 to the nucleus, away from free chains.

Q5T2D3, PMID 35675826 (Du et al. 2022, Cell Metab; human family genetics,
Otud3 knockout mice on a high-fat diet and cell experiments): glucose and
fatty acids stimulate CREB-binding-protein-dependent acetylation of OTUD3,
which promotes its nuclear translocation, where it stabilizes PPARD. The
UniProt PTM line reads: glucose and fatty acids stimulate CREBBP-dependent
acetylation, promoting its nuclear translocation.

l09_otud3 keeps a cytosolic OTUD3 that cleaves free K6- and K11-linked
diubiquitin and so returns monomers to the pool UBA1 and UBA6 charge. Add
the acetylated form and the move to the nucleus. The nutrient signals are
the cytosolic glucose of l08_trarg1 and the palmitate that droplet lipolysis
releases in l05_pnpla2, both read and not consumed, and the acetyl group
comes from the cytosolic acetyl-CoA of l01_naa80, leaving CoA. So a fed
cytosol now withdraws OTUD3 from chain cleavage, which lowers free ubiquitin
recovery, and spends acetyl units that N-terminal actin acetylation also uses.

The documented nuclear job, deubiquitinating PPARD, needs a PPARD stock the
cell does not have. It is unknown here, not zero, and is left for a later
change. Glucose and palmitate are zero by default, so only the assumed basal
acetylation runs. Compare free diubiquitin cleavage and free ubiquitin across
glucose and lipolysis inputs. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.acetylation import crebbp
from runs.contributions.l01_naa80 import coa, donor as acetyl_coa
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l09_otud3 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NutrientAcetylation(Component):
    source = (
        "PMID 35675826 for the modification, its dependence on CBP and "
        "nutrients, and the direction. No rate, site or affinity is given. "
        "Assume one acetyl group per OTUD3 and a basal 0.1/(U² T) transfer, "
        "a third of the CREBBP histone coefficient in runs.acetylation, with "
        "each nutrient able to double it at saturation and a 1 U half "
        "response, the reference amount, with no molar mapping. CREBBP is "
        "read and retained. The cell holds it in the nucleus, so this step "
        "stands for transfer during transient visits or by a cytoplasmic "
        "fraction; the paper does not resolve where the transfer happens."
    )
    catalyst: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _gate = 1 + sugar / (half + sugar) + lipid / (half + lipid)
    acetylate = cycle(
        rate=activity * catalyst * plain * _gate,
        per_cycle=[move(1, plain, marked), move(1, donor, spent)],
        publish_extent=True,
    )


class MarkedEntry(Component):
    source = (
        "PMID 35675826 for the translocation. The carrier is not named, so "
        "assume first-order entry over 2 T, as for marked HABP4 leaving the "
        "nucleus in l09_habp4_pkc. Removal of the mark and the return to the "
        "cytosol are lumped into one 10 T step, since no deacetylase is "
        "named; the enzyme and the compartment of removal are unknown."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)
    restore = cycle(rate=reset * inside,
                    per_cycle=[spend(1, inside), form(1, plain), form(1, acetate)],
                    publish_extent=True)


marked = cell.stock(cytosol, "acetyl_otud3", U)
nuclear = cell.stock(nucleus, "acetyl_otud3", U)
acetate = cell.stock(nucleus, "otud3_released_acetate", U)
# Cytosolic OTUD3 keeps its declaration, start, policy, supply and loss in
# l09_otud3. Acetyl-CoA, CoA, glucose and palmitate stay with their owners.
parts: tuple[Component, ...] = (
    NutrientAcetylation(catalyst=crebbp, plain=active, sugar=glucose, lipid=palmitate,
                        marked=marked, donor=acetyl_coa, spent=coa).named("l09_otud3_acetylation"),
    MarkedEntry(outside=marked, inside=nuclear, plain=active,
                acetate=acetate).named("l09_acetyl_otud3_entry"),
    Access(pool=marked).named("l09_acetyl_otud3_access"),
)
# OTUD3 is conserved over the cytosolic pool, its bound diubiquitin states in
# l09_otud3, the acetylated cytosolic form and the nuclear form, with one
# acetyl group on each marked unit until it is returned as acetate.
start: dict[Stock, Quantity] = {marked: 0 * U, nuclear: 0 * U, acetate: 0 * U}
