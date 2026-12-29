"""Q9P104. Can BDNF occupancy persist in a MAPK-facing adaptor state?

PMID 16647839 supports PTB recruitment, TrkB-dependent DOK5 marking
and a neurotrophin MAPK response. Treat ligand-occupied TrkB pairs
as already primed. Reserve one effective docking site per pair and
follow one representative tyrosine transfer. While held, defer ligand
escape and other signaling. Assume marked complexes act via rapid
Ras coupling to neuronal RAF. No direct DOK5 catalysis. Stop before
phosphatase recycling of released adaptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_syn1 import occupied, raf, substrate, mek1, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DokFiveSignal(Component):
    source = (
        "Assume unit encounter and marking rates at unit input, "
        "2 T adapter residence. Apply the l01_syn1 MEK1 transfer "
        "scale only to RAF capacity left by its receptor response. "
        "With common 0.5 U midpoint the two response fractions sum "
        "to (available + marked)/(0.5 U + available + marked)."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    write = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    relay = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * receptor * adaptor,
                 per_cycle=[move(1, receptor, held), spend(1, adaptor)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, receptor), form(1, adaptor)])
    mark = cycle(rate=write * held * atp, per_cycle=[move(1, held, marked), move(1, atp, adp)])
    detach = cycle(rate=off * marked, per_cycle=[move(1, marked, receptor), form(1, released)])
    _remaining = 0.5 * U / (0.5 * U + receptor)
    activate = cycle(rate=relay * kinase * target * atp * _remaining * marked /
                     (0.5 * U + receptor + marked),
                     per_cycle=[move(1, target, product), move(2, atp, adp)], publish_extent=True)


free, held, marked, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_dok5", "bdnf_trkb_dok5", "bdnf_trkb_pdok5", "released_pdok5",
))
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("trkb_docking_access"),
    Access(pool=free).named("dok5_access"),
    Access(pool=held).named("trkb_dok5_access"),
    DokFiveSignal(receptor=occupied, adaptor=free, held=held, marked=marked, released=released,
                  kinase=raf, target=substrate, product=mek1, atp=atp_c, adp=adp_c),
    synthesis(free, 0 * U / T, source="Optional neuronal adaptor pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T unbound lifetime like RAF."),
)
# Compare SYN1 marking and S6K1 response across DOK5 inputs. Both held
# forms retain a BDNF dimer and a TrkB pair. All states count one adaptor.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
