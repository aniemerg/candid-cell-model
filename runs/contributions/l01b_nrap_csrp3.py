"""UPB-P50461-Q86VF7. Muscle LIM protein bridges N-RAP and alpha-actinin.

PMID 15205937 (Gehmlich et al. 2004, Cell Tissue Res 317:129-136;
pull-down and overlay assays with recombinant human proteins) reports
that wild-type MLP (CSRP3) forms a ternary complex with N-RAP and
alpha-actinin, so the two ligands use separate sites on MLP. The
paper measured no affinity or rate. It also reports weaker binding
and lower stability for the C58G variant; no variant is modeled here.

Striated muscle pulse only. Every input starts empty, so nothing
happens until mobile CSRP3, accessible NRAP and peripheral ACTN2
dimers are supplied together. Mobile CSRP3 held on N-RAP is not
available for telethonin docking or calcineurin recruitment
(l01_csrp3), and escapes that module's first-order loss of the mobile
form. Held N-RAP is not accessible to KLHL41 tagging (l09_klhl41) or
to the actin scaffolding steps (l12_acta1, l01_nrap_actc1), the same
assumption those modules make for occupied N-RAP. A captured ACTN2
dimer is withheld from PIP2 opening and titin Zr7 anchoring (l12_actn2).

Assumed order: CSRP3 binds N-RAP first and the pair then captures one
ACTN2 dimer through the second CSRP3 site. The reverse order is equally
compatible with the evidence and is left out to keep one ternary route.
Count pair and ternary once each toward total NRAP and total CSRP3,
and ternary once toward ACTN2 dimers.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions.l01_csrp3 import free as mobile_csrp3
from runs.contributions.l09_klhl41 import client as accessible_nrap
from runs.contributions.l12_actn2 import dimer as actn2_dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LimScaffoldBridge(Component):
    source = (
        "PMID 15205937, ternary MLP, N-RAP and alpha-actinin complex. "
        "Rates are assumed, not measured: borrow the 1/(U T) encounter at "
        "unit partners and 2 T residence that l01_csrp3 uses for CSRP3 "
        "docking on telethonin. Reversible at both steps, 1:1:1 with one "
        "ACTN2 dimer counted as one partner. Allow two pair pool "
        "equivalents per T across its two exits."
    )
    scaffold: Stock = reads_amount(U)
    lim: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    actinin: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    separate = parameter(0.5 / T, nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    bind = cycle(rate=association * scaffold * lim,
                 per_cycle=[spend(1, scaffold), spend(1, lim), form(1, pair)])
    unbind = cycle(rate=separate * pair,
                   per_cycle=[spend(1, pair), form(1, scaffold), form(1, lim)])
    capture = cycle(rate=recruit * pair * actinin,
                    per_cycle=[spend(1, pair), spend(1, actinin), form(1, ternary)],
                    publish_extent=True)
    release = cycle(rate=leave * ternary,
                    per_cycle=[spend(1, ternary), form(1, pair), form(1, actinin)])


pair = cell.stock(cytosol, "nrap_csrp3", U)
ternary = cell.stock(cytosol, "nrap_csrp3_actn2_dimer", U)
parts: tuple[Component, ...] = (
    LimScaffoldBridge(scaffold=accessible_nrap, lim=mobile_csrp3, pair=pair,
                      actinin=actn2_dimer, ternary=ternary).named("l01b_nrap_csrp3_bridge"),
)
# Compare telethonin-docked CSRP3, tagged NRAP and Zr7-anchored ACTN2 with
# and without this bridge at matched CSRP3, NRAP and ACTN2 pulses.
# Implemented, not exercised: no run has shown the size of these shifts.
start: dict[Stock, Quantity] = {pair: 0 * U, ternary: 0 * U}
