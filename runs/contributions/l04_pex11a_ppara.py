"""Supply PPARA-induced PEX11A to the class I membrane protein route.

R-HSA-1989753. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, citing PMID 19710929 (Wy14643-treated primary
human and mouse hepatocytes). That abstract does not name PEX11A, so
the direction rests on the Reactome curation and no fold change is
used. Select free NCOA1 as the one coactivator and pool the other
listed cofactors as permissive.

O75192 is a peroxisomal membrane protein. Treat each new chain as one
class I client and add it to the additional cargo that l08_pmp_dock
previously received only as a pulse. There it loads PEX19, docks on
membrane PEX3 and is released by l08_pmp_release, so PEX26 capture
and free PEX19 respond to PPARA. PEX11A identity is pooled with other
class I cargo after translation. Its role in peroxisome elongation
and division is not represented, which is a limit of this case and
not a claim of no effect.

Compare a PPARA pulse at fixed PEX19, PEX3 and PEX26 message. Count
one chain per loaded, docked or inserted client. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l08_pmp_dock import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

engaged = cell.stock(cytosol, "pex11a_ribosomes", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("pex11a", ncoa1)
parts += (
    # Cytosolic synthesis on free ribosomes. The chain is captured by PEX19 after release.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=cargo).named("l04_translate_pex11a"),
)
start[engaged] = 0 * U
