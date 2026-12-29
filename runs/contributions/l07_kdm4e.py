"""A K9-selective demethylase shares free tails with HP1 and KDM4B.

B2RXH2 RHEA:60200. PMID 21914792 compares recombinant human catalytic
domains on H3 peptides. Restrict KDM4E to K9me3 and me2. Use separate
oxidations ending at me1, without assigning activity on K36. Assume
rapid oxygen and 2-oxoglutarate exchange with cytosol and buffered iron.
Reader-bound or Ser10-phosphorylated tails remain unavailable.

Vary optional KDM4E abundance at equal K9me3 pulse. The first turnover
removes one HP1 docking opportunity. The second returns a GLP-readable
me1 form. Each consumes one oxygen and one keto acid, keeping the
total number of K9 positions unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l03_bbox1 import keto, gas, succinate
from runs.contributions.l07_setdb2 import me3
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class K9Oxidation(Component):
    source = (
        "PMC3308871. Assume equal 1 U half responses for competing "
        "nucleosomal forms and cosubstrates. Borrow KDM2B limiting 0.5/T."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + tri + di) * (keto / (1 * U + keto)) * (oxygen / (1 * U + oxygen))
    first = cycle(
        rate=_rate * tri,
        per_cycle=[move(1, tri, di), move(1, keto, succinate), spend(1, oxygen),
                   form(1, gas), form(1, released)], publish_extent=True,
    )
    second = cycle(
        rate=_rate * di,
        per_cycle=[move(1, di, mono), move(1, keto, succinate), spend(1, oxygen),
                   form(1, gas), form(1, released)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_kdm4e", U)
released = cell.stock(nucleus, "kdm4e_formaldehyde", U)
start: dict[Stock, Quantity] = {active: 0 * U, released: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional nuclear input with unknown background."),
    degradation(active, 0.25 / T, source="Borrow 4 T mean KDM4A lifetime."),
    K9Oxidation(enzyme=active, tri=me3, di=me2, mono=me1, keto=keto, oxygen=oxygen,
                succinate=succinate, gas=gas, released=released),
)
