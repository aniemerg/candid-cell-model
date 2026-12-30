"""CORUM 8509, PMID 28625565. Centriolar CEP350:FOP recruits
CEP19 before GTP-RABL2B capture. Intrinsic nucleotide exchange
allows repeated handoffs to IFT74:81. At fixed RABL2A input vary
FOP and compare tubulin entry and free CAP350 for wall protection.

Replace direct basal input with precursors. Each basal site, empty
or occupied by either RABL2, retains one of each scaffold subunit.
Count B across apo, GTP, docked, entering and GDP forms. Each
completed round releases one GDP and one phosphate from one GTP.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs import expression_sources
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_rabl2a import RablTwoExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_cep350 import local
from runs.contributions.l12_rabl2b import basal, active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BasalScaffold(SkaPairing):
    source = (
        "Assume one accessible contact per partner and reversible "
        "capture at 1/(U T) as for basal RABL2B with 2 T residence. "
        "Only vacant scaffolds disassemble. Treat recruited CAP350 "
        "as committed to the mother centriole during this interval."
    )


fop, pair, mobile, apo = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_cep43", "centriolar_cep350_fop", "soluble_cep19", "rabl2b_apo",
))
parts: tuple[Component, ...] = (
    BasalScaffold(first=local, second=fop, pair=pair).named("cep350_fop_capture"),
    BasalScaffold(first=pair, second=mobile, pair=basal).named("cep19_localization"),
    Access(pool=pair).named("cep350_fop_access"),
    RablTwoExchange(apo=apo, active=active, inactive=inactive,
                    triphosphate=gtp, diphosphate=gdp).named("rabl2b_exchange"),
    Access(pool=apo).named("rabl2b_apo_access"),
    synthesis(apo, 0 * U / T, source="Optional B input during ciliation."),
    degradation(apo, 0.1 / T, source="Borrow paralog A free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# RABL2B (UniProt Q9UNT1, RHEA:19669) supplies the cytosol pool read by RablTwoExchange.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RABL2B", apo, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
