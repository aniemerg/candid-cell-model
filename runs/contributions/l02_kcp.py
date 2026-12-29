"""Q6ZWJ8 doi:10.1038/nm1217. KCP binds BMP7 and enhances
type I receptor association and SMAD1 phosphorylation. Extrapolate
to a renal pulse of compatible type I/II receptor ensembles also
accessible to BMP2 and BMP4. Assume KCP release on receptor capture.
Each intermediate and active unit holds one BMP7 dimer. Compare
BMP2 occupancy and dual SMAD1 phosphorylation at fixed total BMP7.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_sostdc1 as bmp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KcpPresentation(Component):
    source = (
        "Match BMP2 unit 1/(U T) association and 1/T release, with "
        "a provisional twofold capture advantage for presented BMP7. "
        "Borrow dual SMAD1 transfer kinetics, receptor priming implicit."
    )
    kcp: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    delivery = parameter(2 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=encounter * kcp * ligand, per_cycle=[move(1, ligand, held), spend(1, kcp)])
    escape = cycle(rate=release * held, per_cycle=[move(1, held, ligand), form(1, kcp)])
    direct = cycle(rate=encounter * ligand * receptor,
                   per_cycle=[move(1, ligand, active), spend(1, receptor)])
    present = cycle(rate=delivery * held * receptor,
                    per_cycle=[move(1, held, active), spend(1, receptor), form(1, kcp)])
    detach = cycle(rate=release * active, per_cycle=[move(1, active, ligand), form(1, receptor)])
    signal = cycle(rate=activity * active * substrate * atp,
                   per_cycle=[move(1, substrate, product), move(2, atp, adp)], publish_extent=True)


kcp, ligand, held, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_kcp", "bmp7_outside", "kcp_bmp7", "bmp7_receptor_units",
))
parts: tuple[Component, ...] = (
    KcpPresentation(kcp=kcp, ligand=ligand, held=held, receptor=bmp.free, active=active,
                    substrate=bmp.smad1, product=bmp.smad1_p, atp=bmp.atp_c, adp=bmp.adp_c),
    Access(pool=ligand).named("bmp7_capture_access"),
    Access(pool=held).named("kcp_bmp7_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
