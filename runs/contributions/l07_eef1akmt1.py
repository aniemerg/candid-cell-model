"""Allow K79 and K318 methylation on the same first-pass EEF1A1.

Q8WVE0 RHEA:54192. PMID 26545399 identifies N6AMT2 and human K79
trimethylation. PMID 28663172 distinguishes K79 from K165. Assume a
K79 encounter window preceding K318 solely to keep a single chain
ledger. No obligatory methylation or evidence for ordered catalysis.
Each exit carries the original K79 state implicitly and enters bare
K318. The stock label refers to K318 only.

Move 0.5 U from the bare K318 pulse into bare K79. Compare 0 and 1 U
EEF1AKMT1 at limiting SAM. K79 transfers can lower K318 completion
before GDP loading without changing total EEF1A1 delivered. Count
K79 methyl units on intermediates and cumulative exits. Every complete
double trimethylation costs six SAM and yields six SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_eef1akmt2 import bare as k318
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_mettl22 import KinDelivery, KinMethylation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class K79Transfer(KinMethylation):
    source = (
        "PMID 26545399. Assume the K318 model 0.5/T shared capacity, "
        "1 U half-scales, buffered protons and rapid SAM/SAH exchange."
    )


class K79Exit(KinDelivery):
    source = "Assume a 1 T mean encounter window matching GDP loading at 1 U GDP."


active = cell.stock(cytosol, "active_eef1akmt1", U)
states = tuple(cell.stock(cytosol, f"eef1a1_k79_me{i}", U) for i in range(4))
bare, mono, di, tri = states
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}
parts: tuple[Component, ...] = (
    K79Transfer(enzyme=active, zero=bare, mono=mono, di=di, tri=tri, donor=sam, spent=sah).named("eef1akmt1_k79transfer"),
    *(K79Exit(precursor=s, free=k318).named(f"eef1a1_k79_exit_{i}") for i, s in enumerate(states)),
    *(RemodelerAccess(pool=s).named(f"eef1a1_k79_access_{i}") for i, s in enumerate(states[:3])),
    pt.synthesis(active, 0 * U / T, source="Optional EEF1AKMT1 pulse."),
    pt.degradation(active, 0.05 / T, source="Borrow EEF1AKMT2 20 T effective lifetime."),
)


# EEF1AKMT1 (UniProt Q8WVE0, RHEA:54192) supplies the cytosol pool read by K79Transfer.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EEF1AKMT1", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
