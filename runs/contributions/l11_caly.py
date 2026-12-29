"""Compare Golf activation and NR2B retention with a neuronal CALY pulse.
Count one CALY phosphate, DLG4 and dopamine-DRD1 in ternary, captured
and entered. Captured adds one neck. Retain ligand inside after sorting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_adcy5 import occupied
from runs.contributions.l01_fscn1 import kinase
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l08_dlg4 import dlg4
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalcyonSorting(Component):
    source = (
        "PMID 17081983 EGF phosphoproteomics does not establish direct "
        "transfer. PMID 22843680 PKC-dependent CALY Ser169, PSD-95 "
        "association and D1 internalization. Choose cortical PRKCA as "
        "candidate, assume rapid membrane recruitment of marked CALY "
        "and only marked capture. Assume one mobile DLG4 bridges one "
        "occupied receptor at unit-input rate. Borrow DLG4 4 T dwell "
        "and 1 T post-entry release. Keep phosphate on recycled CALY "
        "and omit turnover in this short pulse."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    sorted_pair: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)])
    capture = cycle(rate=binding * scaffold * marked * receptor,
                    per_cycle=[move(1, receptor, ternary), spend(1, scaffold), spend(1, marked)])
    leave = cycle(rate=escape * ternary,
                  per_cycle=[move(1, ternary, receptor), form(1, scaffold), form(1, marked)])
    sort = cycle(rate=release * entered,
                 per_cycle=[move(1, entered, sorted_pair), form(1, scaffold), form(1, marked)], publish_extent=True)


plain, marked, ternary, captured, entered, inside = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_caly", "caly_ps169", "caly_dlg4_dopamine_drd1", "caly_d1_neck",
        "internal_caly_dlg4_dopamine_drd1", "internal_dopamine_drd1",
    )
)
parts: tuple[Component, ...] = (
    CalcyonSorting(kinase=kinase, plain=plain, marked=marked, scaffold=dlg4, receptor=occupied,
                   ternary=ternary, entered=entered, sorted_pair=inside, atp=atp_c, adp=adp_c),
    Access(pool=ternary).named("caly_sort_or_escape"),
    # PMID 16595675 CALY light chain interaction. Assume KIAA0319 neck kinetics.
    DirectSelection(surface=ternary, pit=neck, captured=captured, internal=entered, membrane=bud,
                    patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                    donor=gtp, released=gdp, pi=phosphate_c).named("caly_d1_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
