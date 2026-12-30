"""Vary BAZ2A at fixed extra SNF2H and nuclear myosin.
Compare Pol I recruitment and 47S release. Count one SNF2H per
NoRC, myosin pair or B-WICH, and one promoter per wrapping event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions import l07_bwich as opening
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NoRCAssembly(opening.BwichAssembly):
    source = (
        "CPX-432, R-HSA-427339. Assume one functional SMARCA5 and "
        "BAZ2A allotment each, copy numbers unresolved. Borrow B-WICH "
        "1 T capture and 2 T residence. Additional free SMARCA5 may "
        "instead join nuclear myosin in a B-WICH partner set."
    )


class MyosinPair(opening.BwichAssembly):
    source = (
        "PMID 16603771. Represent one complementary myosin allotment "
        "per SNF2H. Effective assembly order only. Match NoRC rates."
    )


class RrnaOcclusion(Component):
    source = (
        "PMID 14749393 NoRC-mediated repression of rDNA transcription. "
        "Assume TTF-I recruitment permissive on unoccupied templates. "
        "Represent reversible promoter occlusion without durable "
        "silencing. Match B-WICH unit rate and effective ATP debit, "
        "assuming rapid nucleocytosolic exchange."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    wrapped: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    remodel = cycle(rate=activity * enzyme * exposed * atp,
                    per_cycle=[move(1, exposed, wrapped), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


snf2h, baz2a, myosin, active = (
    cell.stock(nucleus, name, U) for name in
    ("free_smarca5", "free_baz2a", "available_bwich_myosin", "active_norc")
)
parts: tuple[Component, ...] = (
    opening.RemodelerAccess(pool=snf2h).named("free_smarca5_access"),
    opening.RemodelerAccess(pool=myosin).named("free_bwich_myosin_access"),
    NoRCAssembly(available=snf2h, complex_site=baz2a, recruited=active),
    MyosinPair(available=myosin, complex_site=snf2h, recruited=opening.partners),
    opening.RemodelerAccess(pool=opening.partners).named("snf2h_myosin_access"),
    opening.RemodelerAccess(pool=baz2a).named("baz2a_access"),
    RrnaOcclusion(enzyme=active, exposed=opening.sl1_ready, wrapped=opening.wrapped,
                  atp=opening.atp_c, adp=opening.adp_c, pi=opening.phosphate_c),
    *(rule for stock in (snf2h, baz2a, myosin) for rule in (
        synthesis(stock, 0 * U / T, source="Optional free partner supply."),
        degradation(stock, 0.05 / T, source="Borrow BAZ1B free lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (snf2h, baz2a, myosin, active)}


# SMARCA5 (UniProt O60264, RHEA:13065) supplies the nucleus pool read by MyosinPair.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SMARCA5", snf2h, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
