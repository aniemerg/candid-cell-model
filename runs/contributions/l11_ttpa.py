"""Optional hepatocyte vitamin E pulse. Compare PLCD1 access to
surface PIP2 and vitamin arrival. Count loaded and docked in both
carrier and tocopherol totals, plus docked in the PIP2 balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_plcd1 import pip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LoadVitamin(SkaPairing):
    source = (
        "P49638 PMID 27307040 hepatic TTP moves from recycling endosomes "
        "toward plasma membrane with alpha-tocopherol. Assume single cargo "
        "capture at 1/(U T) and escape at 0.5/T. PMID 35579278 EV2 Tab3 "
        "756000 total copies/hepatocyte leaves accessible fraction unknown."
    )


class Presentation(Component):
    source = (
        "PMID 23599266 PDB 3W68 mouse ternary structure. Assume one "
        "surface PI(4,5)P2 opens one human carrier. Test transient binding "
        "with local lipid return, leaving net PIP transport unresolved. "
        "Lump transit and capture at loading scale 1/(U T), release at "
        "1/T under a surface acceptor sink. End before extracellular export."
    )
    loaded: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    arrive = cycle(rate=contact * loaded * lipid,
                   per_cycle=[move(1, loaded, docked), spend(1, lipid)])
    deliver = cycle(rate=release * docked,
                    per_cycle=[move(1, docked, free), form(1, lipid), form(1, surface)],
                    publish_extent=True)


free, cargo, loaded, docked, surface = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "available_ttpa", "recycling_endosome_alpha_tocopherol", "ttpa_alpha_tocopherol",
    "ttpa_alpha_tocopherol_pip2", "surface_alpha_tocopherol"))
parts: tuple[Component, ...] = (
    LoadVitamin(first=free, second=cargo, pair=loaded),
    Presentation(loaded=loaded, lipid=pip2, docked=docked, free=free, surface=surface).named("ttpa_presentation"),
    Access(pool=free).named("free_ttpa_access"),
    Access(pool=loaded).named("loaded_ttpa_access"),
    synthesis(free, 0 * U / T, source="Optional hepatic TTPA pulse."),
    degradation(free, 0.05 / T, source="Borrow E-Syt1 free lipid carrier lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}


# TTPA (UniProt P49638, GO:0120013) supplies the cytosol pool read by LoadVitamin.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TTPA", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
