"""UPB-Q99996-Q9P1Y5. Golgi AKAP450 tethers CAMSAP3-protected minus ends.

PMID 28089391 (Wang et al. 2017, J Genet Genomics; cultured
epithelial cells, co-precipitation and knockdown): CG-NAP, which is
AKAP450 (AKAP9), binds Nezha/CAMSAP3 and supports CAMSAP3-dependent
clustering of Golgi membranes. Depleting either protein fragments the
Golgi. The abstract gives no rate and does not say whether myomegalin
is required, as it is for CAMSAP2 (PMID 27666745).

The state that matters is a CAMSAP3-protected end (l01_camsap3
protected) held on Golgi-docked AKAP450 (l02_akap9 docked). No enzyme
is activated by the contact. What responds is what the two partners
can still do. A tethered end is out of reach of katanin trimming
(l12_katanin_camsap3), so the katanin substrate is the patch that is
not tethered, and it cannot also dock at junctional PLEKHA7
(l01_camsap3). The AKAP450 scaffold it occupies cannot load
gamma-TuRC (l02_akap9) or myomegalin (l12_camsap2), and it is not
subject to the unpaired scaffold loss in l01b_pde4dip_akap9.

Assumed: the bare GM130:AKAP450 scaffold is the binding form, one end
per scaffold, with the l12_camsap2 tether values of 1/(U T) attachment
and 2 T residence. Golgi membrane clustering itself has no stock here.
Hepatocyte CAMSAP3 near 96400 copies per cell (PMID 35579278) and
CAMSAP3 and AKAP9 half-lives near 30 h (PMID 29449567) are whole-cell
values that set no local amount or rate. The tethered state retains
the end, its CAMSAP3, one lattice dimer, and one GM130:AKAP450 unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_camsap3 import protected
from runs.contributions.l02_akap9 import docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiEndTether(Component):
    source = (
        "PMID 28089391 contact. Rates assumed, borrowed from the "
        "CAMSAP2 Golgi tether in l12_camsap2: 1/(U T) at unit end and "
        "scaffold, 0.5/T release. Both partners return on release."
    )
    protected: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    attach = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    tether = cycle(rate=attach * protected * scaffold,
                   per_cycle=[move(1, protected, anchored), spend(1, scaffold)],
                   publish_extent=True)
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, protected), form(1, scaffold)])


anchored = cell.stock(cytosol, "golgi_akap450_camsap3_end", U)
parts: tuple[Component, ...] = (
    GolgiEndTether(protected=protected, scaffold=docked,
                   anchored=anchored).named("l01b_camsap3_akap9_tether"),
)
# Compare junctional CAMSAP3 ends, katanin-trimmed patches and loaded
# gamma-TuRC across AKAP450 pulses at fixed CAMSAP3 and end input.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {anchored: 0 * U}
