"""Reassign a subset of two captured RNA pools to an earlier state
missing UTP11. One can proceed via FSAF1 and BMS1, the other via
RRP36. Each precursor holds one 47S and later one UTP11, retained
in recycled sets. Compare trimer demand and BMS1 GTP use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_fsaf1 import captured
from runs.contributions.l05_mpp10 import partial
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class Utp11Entry(Component):
    source = (
        "Q9Y3A2 PMID 34516797 human SSU processome, PDB 7MQA. "
        "Assume one UTP11 per set, allocated before MPP10 as an "
        "accounting order. Borrow 4/(U T) recruitment from l05_mpp10 "
        "on both arms. No direct cleavage or arm preference assigned."
    )
    protein: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    recruitment = parameter(4 / (U * T), nonnegative=True)
    load = cycle(rate=recruitment * protein * precursor,
                 per_cycle=[move(1, precursor, complete), spend(1, protein)], publish_extent=True)


free = cell.stock(nucleus, "free_utp11", U)
cluster = cell.stock(nucleus, "pre_cluster_lacking_utp11", U)
rrp36 = cell.stock(nucleus, "precursor_before_utp11_mpp10_rrp36", U)
# UTP11 (UniProt Q9Y3A2, GO:0032040) supplies the nucleus pool read by Utp11Entry.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "UTP11", free, 0 * U / T,
    source='Optional UTP11 nuclear arrival.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    Utp11Entry(protein=free, precursor=cluster, complete=captured).named("utp11_cluster"),
    Utp11Entry(protein=free, precursor=rrp36, complete=partial).named("utp11_rrp36"),
    Access(pool=free).named("utp11_access"),
    *expression_birth.parts,
    degradation(free, 0.05 / T, source="Borrow FSAF1 free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, cluster: 0 * U, rrp36: 0 * U}
start.update(expression_birth.start)
