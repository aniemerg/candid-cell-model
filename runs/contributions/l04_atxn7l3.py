"""PMIDs 21746879 and 27132940. Human biochemical evidence
supports competition for ATXN7L3 and ENY2 by USP22 and USP27X.
Resolve nuclear USP22 joining ATXN7L3 before the existing ATXN7
step. Supply separate optional precursors in place of an equal
amount of preassembled module. Assume binary adaptor capture
precedes ENY2 recruitment for SAGA-independent USP27X.

At equal supplemental USP22 vary USP27X for ATXN7L3 allocation,
H2BK120ub and ENY2 available for GANP. Count ATXN7L3 in each
binary and each completed module including retirement. One ENY2
per active module. Return one ubiquitin and K120 site per cleavage
with buffered water. Do not infer transcript output from mark loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l01_atxn7 as core, l07_eny2 as saga
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class IndependentRemoval(saga.H2bRemoval):
    source = "Borrow SAGA 0.2/(U T) for the complete USP27X module pending relative activity."


adaptor, usp22, usp27x, partial, active = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "free_atxn7l3", "free_usp22", "free_usp27x", "usp27x_atxn7l3", "usp27x_atxn7l3_eny2",
    )
)
parts: tuple[Component, ...] = (
    *(rule for enzyme in (usp22, usp27x) for rule in (
        synthesis(enzyme, 0 * U / T, source="Optional nuclear subunit pulse."),
        degradation(enzyme, 0.05 / T, source="Match free SAGA module lifetime of 20 T."),
    )),
    *(Access(pool=pool).named("atxn7l3_" + key) for key, pool in (
        ("free", adaptor), ("usp22", usp22), ("usp27x", usp27x), ("pair", core.pair), ("partial", partial),
    )),
    # Assume equal affinity with ENY2-like 1 T unit encounters and 2 T dwell.
    CapPartner(cap=usp22, partner=adaptor, occupied=core.pair,
               association=1 / (U * T)).named("usp22_atxn7l3_pair"),
    CapPartner(cap=usp27x, partner=adaptor, occupied=partial,
               association=1 / (U * T)).named("usp27x_atxn7l3_pair"),
    saga.Eny2Binding(available=saga.nuc, complex_site=partial, recruited=active).named("assemble_usp27x"),
    IndependentRemoval(enzyme=active, marked=saga.h2b.marked, site=saga.h2b.site, ub=saga.ubiquitin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# USP27X (UniProt A6NNY8) supplies the nucleus pool read by CapPartner.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "USP27X", usp27x, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
