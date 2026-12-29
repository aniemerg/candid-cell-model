"""Free SNX2 docks kalirin on the endosome and raises its RAC1 loading.

Which activity is altered and in what direction: KALRN guanine-nucleotide
exchange on RAC1 goes up. UniProtKB O60749 (2026_04) Function states that
SNX2 promotes KALRN- and RHOG-dependent but retromer-independent membrane
remodeling such as lamellipodium formation, and that the function depends
on the GEF activity of KALRN (PMID 20604901). Direction and the
requirement for GEF activity are therefore MEASURED; the size is not.

The intermediate resolved here is the complex itself: free SNX2 on the
PtdIns(3)P-containing early endosome membrane (MEASURED lipid preference,
PMID 16179610) and one active kalirin-7 form a reversible 1:1 unit, and
that unit, not SNX2 by itself, carries the exchange activity. Retromer
independence is respected: the partner is the free SNX2 pool, not the
SNX2:SNX6 unit of l01b_snx2_snx6, and no ESCPE-1 cargo, motor or Golgi
return step is touched.

What another component sees:
  * The shared substrate is the one cytosolic RAC1-GDP pool declared by
    l12_kalrn and the active RAC1 pool of l11_armus, which about 35 GEF and
    GAP modules already read. Loading here spends RAC1-GDP and GTP and
    releases GDP exactly as the l12_kalrn cytosolic exchange does, so the
    two routes compete for one substrate and one nucleotide pool.
  * Docking spends active kalirin-7 out of the l12_kalrn pool and returns it
    on release, so the GEF is counted once and is never consumed by
    catalysis: the complex is retained through every loading cycle.
  * Free SNX2 taken into the complex is no longer available to pair with
    SNX6 (l01b_snx2_snx6) or SNX32 (l11_snx2_snx32), so retromer unit
    formation and Golgi return fall as the KALRN route grows. That
    competition is the cost of the retromer-independent pool and is the
    change other components will see first.

Ownership: l01b_snx2_snx6 owns free SNX2, its starting amount and its
`endosomal_snx2_access` policy; l12_kalrn owns active kalirin-7, its supply
and loss, the RAC1-GDP declaration and the GTP hydrolysis reset that
returns active RAC1 to RAC1-GDP. This module declares only the complex, and
adds no second supply, loss, reset or policy for anything it imports. SNX2
at 1.88e+05 copies/cell in primary human hepatocytes (MEASURED whole-cell
total, PMID 35579278, Niu et al. EV2 Tab3 row 2489) is already recorded by
that owner; ploidy, the endosomal fraction and the fraction free of SNX5,
SNX6 or SNX32 are unknown, not zero, so no amount is set here.

Rates: BORROWED 1/(U T) association and 0.5/T release from the endosomal
heterodimer scales used for the same SNX2 pool in l01_snx6 and
l01b_snx2_snx6. The local exchange constant is an ASSUMED fourfold multiple
of the 1/(U^2 T) cytosolic kalirin exchange in l12_kalrn. That factor is
what makes the promotion a promotion rather than a relocation: with equal
per-GEF chemistry, moving kalirin into the complex would leave total RAC1
loading unchanged. It stands in for two-dimensional co-localization of the
docked GEF with prenylated, membrane-anchored RAC1-GDP, which this cell
does not yet hold as a separate membrane pool; declaring that pool, with
one owner, would replace the factor with geometry. No measured
SNX2-dependent exchange rate is available, and PMID 20604901 is read for
direction and GEF dependence only. RHOG, named in the same sentence as a
parallel requirement, has no stock in this cell and is left out rather than
guessed at; it is the obvious mediator to add next.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01b_snx2_snx6 import two
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import gef, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KalirinDocking(Component):
    """Reversible 1:1 docking of active kalirin-7 on free endosomal SNX2.

    Both partners are conserved: each arrival spends one SNX2 and one GEF
    and each departure returns them, so neither pool is destroyed by the
    contact. This is the retromer-independent pool, so the SNX2 taken here
    is the free protein and not an assembled SNX-BAR unit.
    """
    source = __doc__
    sorter: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=association * sorter * enzyme,
                 per_cycle=[spend(1, sorter), spend(1, enzyme), form(1, complex)],
                 publish_extent=True)
    undock = cycle(rate=release * complex,
                   per_cycle=[spend(1, complex), form(1, sorter), form(1, enzyme)],
                   publish_extent=True)


class DockedExchange(Component):
    """The docked GEF loads RAC1-GDP with GTP and is retained.

    Same chemistry and the same shared pools as the cytosolic l12_kalrn
    exchange, at the assumed enhanced local constant documented above. GTP
    is spent and GDP released with each nucleotide swap, so the exchange is
    not free. Hydrolysis back to RAC1-GDP stays with l12_kalrn, which owns
    that reset, so active RAC1 made here still decays by one route only.
    """
    source = __doc__
    complex: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(4 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * complex * loaded * donor,
                 per_cycle=[move(1, loaded, active), move(1, donor, released)],
                 publish_extent=True)


docked = cell.stock(cytosol, "endosomal_snx2_kalirin7", U)
parts: tuple[Component, ...] = (
    KalirinDocking(sorter=two, enzyme=gef, complex=docked).named("l11_snx2_kalrn_docking"),
    DockedExchange(complex=docked, loaded=inactive, active=rac, donor=gtp,
                   released=gdp).named("l11_snx2_kalrn_exchange"),
)
# The complex starts empty: it only appears when both an SNX2 pulse and an
# active kalirin pulse are supplied by their owners, which is the condition
# the promotion is meant to be read under.
start: dict[Stock, Quantity] = {docked: 0 * U}
