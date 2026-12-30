"""Cytosolic OLA1 partitions one catalytic pool between ATP and GTP.

Q9NTK5, PMID 17430889 reports stronger binding and more efficient
hydrolysis of ATP than GTP by purified human OLA1. Transfer only
the preference. Use free nucleotides, excluding those held by other
proteins. At fixed OLA1 vary ATP and compare GTP use by cyclase
and ATP use by myosin. Each event preserves one nucleoside and
returns one free phosphate. Water and protons are buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NucleotidePartition(Component):
    source = (
        "Assume rapid competition at one site with effective half "
        "scales of 1 U ATP and 2 U GTP alone. Assume turnover 1/T "
        "on ATP and 0.5/T on GTP, with a joint 1/T upper bound."
    )
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    atpase = parameter(1 / T, nonnegative=True)
    gtpase = parameter(0.5 / T, nonnegative=True)
    _a = atp / (1 * U)
    _g = gtp / (2 * U)
    _free = enzyme / (1 + _a + _g)
    adenylate = cycle(rate=atpase * _free * _a,
                      per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)
    guanylate = cycle(rate=gtpase * _free * _g,
                      per_cycle=[move(1, gtp, gdp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_ola1", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional cytosolic ATPase pulse."),
    degradation(active, 0.05 / T, source="Assume 20 T active lifetime beyond the nucleotide pulse."),
    NucleotidePartition(enzyme=active, atp=atp_c, adp=adp_c, gtp=gtp, gdp=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# OLA1 (UniProt Q9NTK5, GO:0045296) supplies the cytosol pool read by NucleotidePartition.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "OLA1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
