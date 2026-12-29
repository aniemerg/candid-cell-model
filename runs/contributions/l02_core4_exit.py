"""MAR07175. The existing B3GNT6 supplies core 3, GCNT3 adds the
beta1,6 branch. PMID 11506160 motivates a LacNAc-bearing core 4
endpoint and beta4GalT acceptor comparison. Select B4GALT1 as a
candidate (P15291, PMID 821753). Assume only one terminal GlcNAc
accessible per core, without fixing arm preference or excluding IV.

At matched initiated mucin and UDP-Gal, vary GCNT3. Compare
galactosylation of the separate secretory glycopeptide tracer.
Use equal 2 T exit for extended and unextended core 4. Count one
UDP-Gal per extended site including secreted, and two UDP-GlcNAc
per core 4 downstream of GalNAc. Later capping is unresolved.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_b3gnt6 import core4
from runs.contributions.l11_b4galt1 import GalTransfer, GlycopeptideExit, free, gal, golgi_stock, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreFourGalactose(GalTransfer):
    source = "Transfer the l11_b4galt1 secretory tracer kinetics to one accessible mucin branch."


extended = golgi_stock("mucin_core4_lacnac")
early = cell.stock(cytosol, "secreted_mucin_core4", U)
mature = cell.stock(cytosol, "secreted_mucin_core4_lacnac", U)
parts: tuple[Component, ...] = (
    CoreFourGalactose(active=free, donor=gal, acceptor=core4, product=extended, released=udp),
    GlycopeptideExit(substrate=core4, processed=extended, early=early,
                     mature=mature).named("core4_mucin_exit"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (extended, early, mature)}
