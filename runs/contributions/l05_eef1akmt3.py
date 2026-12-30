"""Q96AZ1 RHEA:54192 PMIDs 28108655 and 28663172. Human
EEF1AKMT3 modifies K165. GTP dependence and aminoacyl-tRNA
stimulation motivate a short window on the assembled ternary
complex. Use Trp-tRNA as one example without codon preference.
Track a first encounter only. Neither methyl transfer nor exit
hydrolyzes GTP. l06_trp_ternary owns decoding and dissociation.

Redistribute an initial unmodified Trp ternary cohort into bare,
without copying GTP, EEF1A1 or charged tRNA. At equal initial
SAM vary EEF1AKMT3 and compare K318 delivery and decoding. Assume
no change in delivery per mark. Count methyl equivalents in each
state and its exit extent. Each transfer exchanges one SAM for SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l06_trp_ternary import ternary
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_mettl22 import KinMethylation, KinDelivery
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class K165Transfer(KinMethylation):
    source = "Borrow K318 distributive 0.5/T turnover, 1 U half-scales and rapid SAM/SAH exchange."


class K165Exit(KinDelivery):
    source = "Assume 1 T residence before joining the common Trp ternary pool, independent of K165 state."


active = cell.stock(cytosol, "active_eef1akmt3", U)
states = tuple(cell.stock(cytosol, f"eef1a1_gtp_trp_k165_me{i}", U) for i in range(4))
bare, mono, di, tri = states
parts: tuple[Component, ...] = (
    K165Transfer(enzyme=active, zero=bare, mono=mono, di=di, tri=tri, donor=sam, spent=sah),
    *(K165Exit(precursor=s, free=ternary).named(f"k165_exit_{i}") for i, s in enumerate(states)),
    *(RemodelerAccess(pool=s).named(f"k165_access_{i}") for i, s in enumerate(states[:3])),
    synthesis(active, 0 * U / T, source="Optional cytosolic EEF1AKMT3 input."),
    degradation(active, 0.05 / T, source="Borrow EEF1AKMT2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}


# EEF1AKMT3 (UniProt Q96AZ1, RHEA:54192) supplies the cytosol pool read by K165Transfer.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EEF1AKMT3", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
