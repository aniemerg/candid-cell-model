"""MAR03586 P38571. PMID 21641547 macrophage lipid droplet
mobilization by autophagy and lysosomal lipase. Compare ER CES1
access and NPC delivery as charged LC3 changes. One traced sterol
per patch, counted through droplet, closed carrier and lysosome.
Only direct CES1 release supplies cytosolic linoleate immediately.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l09_phagophore as ph
from runs.contributions.l05_soat1_lin import ester as stored
from runs.contributions.l06_lipa_c16 import PalmitateSalvage, ldl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DropletPartition(Component):
    source = (
        "Assume optional macrophage loading. Net sequestration "
        "into a lipophagy-accessible droplet at a suggested 0.1/T, slower than "
        "CES1 hydrolysis at unit enzyme. Off by default. Borrow "
        "one LC3-PE unit per captured patch with closure implicit."
    )
    stored: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    sequestration = parameter(0/T, nonnegative=True)
    partition = flow(source=stored, target=patch, rate=sequestration * stored, publish_total=True)


class LinoleateSalvage(PalmitateSalvage):
    source = (
        "Human-GEM MAR03586. Borrow C16 LIPA dilute coefficient "
        "0.5/(U T) for delivered C18:2 with buffered water and acidic pH."
    )


patch = cell.stock(cytosol, "droplet_cholesteryl_linoleate", U)
carrier = cell.stock(cytosol, "lc3_pe_cholesteryl_linoleate", U)
ester = cell.stock(ldl.lysosome, "cholesteryl_linoleate", U)
acid = cell.stock(ldl.lysosome, "linoleate", U)
parts: tuple[Component, ...] = (
    DropletPartition(stored=stored, patch=patch).named("lipa_lin_dropletpartition"),
    Access(pool=stored).named("er_cholesteryl_linoleate_access"),
    ph.Expansion(catalyst=ph.active, cargo=patch, charged=ph.charged, lipid=ph.lipid,
                 closed=carrier).named("linoleate_lipophagy"),
    ph.AutophagicDelivery(closed=carrier, ready=ph.ready, cis=ph.cis, delivered=ester,
                          outer=ph.outer, available=ph.lys.ready,
                          spent=ph.lys.spent).named("linoleate_lysosomal_delivery"),
    LinoleateSalvage(enzyme=ldl.lipa, substrate=ester, sterol=ldl.sterol, acid=acid),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (patch, carrier, ester, acid)}
