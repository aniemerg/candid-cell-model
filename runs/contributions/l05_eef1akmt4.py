"""P0DPD7 RHEA:51736. PMID 28520920 reports higher K36 methyl
states as well as nucleotide modulation. Apply one SAM transfer
at a time up to three on a first-pass GTP-EEF1A1 cohort. Assume
the same capacity as K165 and leave ATP modulation unresolved.
A Trp-tRNA encounter leads into l05_eef1akmt3. Independent exit
returns the loaded factor to all aminoacyl-tRNA routes. This
ordering is illustrative. No obligatory modification at either site.

Move a pulse from loaded to bare without changing bound GTP. Vary
EEF1AKMT4 with fixed WARS1 and SAM. Compare K165 delivery to Trp
decoding. Count K36 marks by state and both exit extents. Up to
six SAM give six SAH on a chain completing both methylation series.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l05_eef1akmt3 import bare as k165
from runs.contributions.l06_wars1 import charged
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_mettl22 import KinMethylation, KinDelivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class K36Transfer(KinMethylation):
    source = "Borrow K165 0.5/T capacity, unit half-scales and rapid SAM/SAH exchange."


class K36Exit(KinDelivery):
    source = "Borrow K165 1 T encounter window before joining GTP-EEF1A1."


class TrpEncounter(Component):
    source = "Borrow l06_trp_ternary capture. Each exit carries one GTP and one charged tRNA."
    factor: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * factor * trna,
                 per_cycle=[move(1, factor, ternary), spend(1, trna)], publish_extent=True)


active = cell.stock(cytosol, "active_eef1akmt4", U)
states = tuple(cell.stock(cytosol, f"eef1a1_gtp_k36_me{i}", U) for i in range(4))
bare, mono, di, tri = states
parts: tuple[Component, ...] = (
    K36Transfer(enzyme=active, zero=bare, mono=mono, di=di, tri=tri, donor=sam, spent=sah),
    *(K36Exit(precursor=s, free=loaded).named(f"k36_exit_{i}") for i, s in enumerate(states)),
    *(TrpEncounter(factor=s, trna=charged, ternary=k165).named(f"k36_trp_{i}") for i, s in enumerate(states)),
    *(Access(pool=s).named(f"k36_access_{i}") for i, s in enumerate(states)),
    synthesis(active, 0 * U / T, source="Optional EEF1AKMT4 input."),
    degradation(active, 0.05 / T, source="Borrow EEF1AKMT3 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}


# EEF1AKMT4 (UniProt P0DPD7, RHEA:51736) supplies the cytosol pool read by K36Transfer.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EEF1AKMT4", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
