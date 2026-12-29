"""PMID 21436455 supports FGFR4 and beta-Klotho dependent
hepatic signaling via ERK and p90RSK. FGF19 is the ligand. PMID
16763566 identifies RSK as a direct eIF4B Ser422 kinase. Supply
only the competent hepatic receptor units, extracellular ligand,
responsive RAF fraction and inactive MEK1 cohort in this scenario.

Count one ligand per available receptor unit. Approximate Ras and
adaptor coupling by rapid RAF recruitment with 1 U receptor half
response. This recruitable RAF cohort excludes active l12_pak5 RAF1.
Match dual ATP transfer to MEK1 at 1/T with unit partners. MEK1 to
ERK2 remains with l10_dusp7. Borrow l06_rsk_riok2 ERK half response,
assuming permissive PDK1. One more ATP enables one eIF4B allotment.
Assume stable receptor and RAF pools over a short pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional
from runs.contributions.l12_pak5 import substrate
from runs.contributions.l10_dusp7 import mek1, active as erk
from runs.contributions.l06_rsk_riok2 import rsk
from runs.contributions.l06_s6k2 import reserve
from runs.contributions.l06_linear import accessory
from runs.contributions.l10_exchange import atp_c, adp_c


class HepaticRelay(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    raf: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mek1: Stock = reads_amount(U)
    erk: Stock = reads_amount(U)
    rsk: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    unbind = cycle(rate=dissociation * occupied,
                   per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    activate = cycle(rate=transfer * raf * occupied / (1 * U + occupied) * substrate * atp,
                     per_cycle=[move(1, substrate, mek1), move(2, atp, adp)], publish_extent=True)
    mark = cycle(rate=transfer * rsk * erk / (0.1 * U + erk) * reserve * atp,
                 per_cycle=[move(1, reserve, accessory), move(1, atp, adp)], publish_extent=True)


ligand = cell.stock(cytosol, "extracellular_fgf19", U)
receptor = cell.stock(cytosol, "fgfr4_klb", U)
occupied = cell.stock(cytosol, "fgf19_fgfr4_klb", U)
raf = cell.stock(cytosol, "fgfr4_responsive_raf", U)
reaction = HepaticRelay(
    ligand=ligand,
    receptor=receptor,
    occupied=occupied,
    raf=raf,
    substrate=substrate,
    mek1=mek1,
    erk=erk,
    rsk=rsk,
    reserve=reserve,
    accessory=accessory,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    ligand: 0 * U,
    receptor: 0 * U,
    occupied: 0 * U,
    raf: 0 * U,
}
