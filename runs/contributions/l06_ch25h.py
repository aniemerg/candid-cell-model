"""Compare COPII delivery at fixed buffered membrane cholesterol
as CH25H processes newly available cholesterol. Each held complex
contains one 25HC, one INSIG2 site and one SCAP cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_sc5d import cholesterol, nadph, nadp
from runs.contributions.l06_insig2 import sites, cargo
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CholesterolHydroxylation(Component):
    source = (
        "O95992 PMID 9852097, Human-GEM MAR01776. Net NADPH charge "
        "absorbs electron transfer partners. Assume rapid ER access, "
        "buffered water, proton and iron loading. Set 1/T turnover "
        "and independent unit midpoints for a short pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(1/T, nonnegative=True)
    conversion = cycle(rate=turnover * enzyme * substrate / (1*U + substrate)
                       * reduced / (1*U + reduced) * gas / (1*U + gas),
                       per_cycle=[move(1, substrate, product), move(1, reduced, oxidized),
                                  spend(1, gas)], publish_extent=True)


class OxysterolCapture(Component):
    source = (
        "PMID 33446483 human SCAP–INSIG2 cryo-EM with one interfacial "
        "25HC. Assume effective ternary encounter at l02_insig2 maximal "
        "capture scale for unit ligand and 0.2/T dissociation for either cargo."
    )
    ligand: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1.8/(U*U*T), nonnegative=True)
    off = parameter(0.2/T, nonnegative=True)
    capture = cycle(rate=association * ligand * available * mobile,
                    per_cycle=[move(1, mobile, held), spend(1, available), spend(1, ligand)],
                    publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, mobile), form(1, available), form(1, ligand)])


active, ligand, first, second = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "er_active_ch25h", "er_25_hydroxycholesterol", "insig2_25hc_srebf1_scap", "insig2_25hc_srebf2_scap",
))
parts: tuple[Component, ...] = (
    CholesterolHydroxylation(enzyme=active, substrate=cholesterol, product=ligand,
                             reduced=nadph, oxidized=nadp, gas=oxygen),
    Access(pool=ligand).named("er_25hc_access"),
    *(OxysterolCapture(ligand=ligand, available=sites.available, mobile=m, held=h).named(label)
      for m, h, label in ((cargo.er1, first, "retain_25hc_srebf1"), (cargo.er2, second, "retain_25hc_srebf2"))),
    synthesis(active, 0 * U/T, source="Optional ER CH25H arrival."),
    degradation(active, 0.05/T, source="Assume 20 T residence versus 5 T SCAP binding lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
