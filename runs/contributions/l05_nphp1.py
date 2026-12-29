"""O15259 NPHP1. The SH3 site holds unmodified BCAR1 without NPHP4.

Donaldson et al. 2000 (Exp Cell Res 256:168; binding assays and
polarized epithelial cells): the nephrocystin SH3 domain binds
p130Cas (BCAR1) directly and both sit at cell-cell contacts. NPHP4
interacts with nephrocystin (entry reference PMID 12244321). Its
contact is taken to lie outside the SH3 domain, an assumption here.
GO:0005911 IDA (PMID 21565611) places NPHP1 at cell-cell junctions.

l12_nphp4 let BCAR1 join only the NPHP1-NPHP4 pair. With separate
sites the other order is open too: NPHP1 captures BCAR1 first and NPHP4
joins afterwards, reaching the same ternary state. The binding square
closes with one capture and one residence on every edge.

Limiting site: one SH3 per NPHP1 for Cas, whatever the NPHP4 level.
Limiting subunit for the PYK2-competent ternary of l12_nphp4: NPHP4.
With NPHP4 scarce, junctional NPHP1 still withholds unmodified BCAR1
from the FAK and PYK2 marking routes that draw on the same bare pool
(l10_ptpn12 owner), so less marked Cas reaches the CPX-12912 adhesion
assembly of l02_cas. Release returns it. PYK2 priming on the pair
without NPHP4 is not assumed.

Optional renal epithelial cohort, empty by default as in l12_nphp4.
Compare marked Cas and adhesion recruitment at equal bare BCAR1 across
NPHP1 with NPHP4 absent. Count the pair toward NPHP1 and BCAR1 totals.
Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ptpn12 import bare
from runs.contributions.l12_nphp4 import NephrocystinContact, four, one, ternary
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Sh3CasContact(NephrocystinContact):
    source = (
        "O15259, Exp Cell Res 256:168, SH3 to p130Cas. No affinity "
        "converted. Borrow the l12_nphp4 1/(U T) capture and 2 T "
        "residence on both new edges so the square stays balanced. "
        "Assumed: the two sites are independent."
    )


pair = cell.stock(cytosol, "nphp1_sh3_bcar1", U)
parts: tuple[Component, ...] = (
    Sh3CasContact(scaffold=one, partner=bare, assembled=pair).named("l05b_nphp1_sh3_cas"),
    Sh3CasContact(scaffold=pair, partner=four, assembled=ternary).named("l05b_nphp4_joins_nphp1_cas"),
    Access(pool=pair).named("l05b_nphp1_cas_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
