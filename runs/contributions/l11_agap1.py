"""Start with a separate pulse of ARF1-loaded endosomal AP-3.
Compare ZnT2 delivery and TMEM192 dimerization with limiting AGAP1.
Each selected coat holds one AP-3 and ARF1-GTP plus the indicated
cargo. Uncoating returns AP-3 and ARF1-GDP, releasing one Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_ap3 as zinc, l05_tmem192 as membrane
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arf1 import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CoatedReturn(Component):
    source = (
        "Q9UPQ3 PMID 12967569 AP-3 delta/sigma interaction and "
        "AGAP1-dependent redistribution. Test ARF1 hydrolysis on "
        "a separately preloaded coat cohort after cargo capture. "
        "Lump docking and delivery with loss of coat. Borrow basal "
        "AP-3 capture 1/(U T) and assume same scale for GAP action. "
        "Retain active GAP. Water buffered. Free sites subsequently "
        "use existing bulk routes with implicit ARF cycle."
    )
    coat: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    select = cycle(rate=capture * coat * cargo, per_cycle=[move(1, cargo, loaded), spend(1, coat)])
    uncoat = cycle(rate=turnover * enzyme * loaded,
                   per_cycle=[move(1, loaded, delivered), form(1, released), form(1, gdp), form(1, pi)],
                   publish_extent=True)


gap, coat, first, second = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "endosomal_agap1", "endosomal_arf1_gtp_ap3", "arf1_ap3_znt2", "arf1_ap3_tmem192"))
parts: tuple[Component, ...] = (
    *(CoatedReturn(coat=coat, cargo=cargo, loaded=loaded, enzyme=gap, released=zinc.sites,
                   delivered=target, gdp=inactive, pi=phosphate_c).named(label)
      for cargo, loaded, target, label in (
          (zinc.precursor, first, zinc.delivered, "agap1_znt2"),
          (membrane.precursor, second, membrane.single, "agap1_tmem192"))),
    Access(pool=coat).named("arf1_ap3_access"),
    synthesis(gap, 0 * U / T, source="Optional AP-3-accessible AGAP1 pulse."),
    degradation(gap, 0.1 / T, source="Borrow surface ASAP2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
