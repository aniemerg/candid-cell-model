"""Follow a neuronal BDNF cohort through TrkB to S6 phosphorylation.

OPM-P23560-P62753, PMID 29143288. BDNF is the extracellular ligand.
PMID 20029971 supports neuronal PI3K-dependent S6K1 Thr389 marking.
Model a TrkB-responsive fraction encountering existing active mTORC1,
with PI3K, calcium/calmodulin and other S6K1 priming permissive.
This conditional route is silent without both receptor engagement and
active mTORC1. PMID 17360704 supports S6K1 phosphorylation of RPS6.
Track one representative site on the existing 40S cohort as for S6K2.

Compare BDNF transcript supply at equal TrkB and kinase inputs. Count
two translated chains per mature ligand dimer and one dimer per occupied
receptor pair. Count one ATP for each resolved Thr389 or S6 transfer.
Follow marked 40S joining. The model does not specify a global gain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l05_processome import mature
from runs.contributions.l06_bp1_priming import deptor
from runs.contributions.l06_gator import active as mtor
from runs.contributions.l06_s6k2_rps6 import marked
from runs.contributions.l07_mecp2 import message
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrophicSignal(Component):
    source = (
        "Assume an autocrine compartment. Lump secretory processing "
        "and dimerization into 1/T chain depletion at 1 U precursor. "
        "Assume 2 T ligand residence and half recruitment at 0.5 U "
        "occupied TrkB pairs. Keep receptor and S6K1 as closed pulses. "
        "Set unit-input kinase hazards to 1/T like S6K2."
    )
    precursor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    mtor: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    maturation = parameter(0.5 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    secrete = cycle(rate=maturation * precursor * precursor,
                    per_cycle=[spend(2, precursor), form(1, ligand)], publish_extent=True)
    capture = cycle(rate=binding * ligand * receptor,
                    per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    release = cycle(rate=escape * occupied, per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    # OPM-Q8TB45-P62753 is indirect. PMC2758791 supports inhibition of
    # mTORC1-dependent S6K1 marking by DEPTOR. Borrow the 1 U midpoint
    # from cap priming and assume 50% maximal inhibition for S6K1.
    # Compare Thr389 extent then marked 40S joining at fixed TrkB input
    # across DEPTOR pulses. Poised plus active kinase stays constant.
    inhibition = parameter(0.5, within=(0, 1))
    _available = mtor * (1 - inhibition * inhibitor / (1 * U + inhibitor))
    activate = cycle(rate=activation * _available * poised * atp * occupied / (0.5 * U + occupied),
                     per_cycle=[move(1, poised, active), move(1, atp, adp)], publish_extent=True)
    mark = cycle(rate=phosphorylation * active * small * atp,
                 per_cycle=[move(1, small, marked), move(1, atp, adp)], publish_extent=True)


engaged, precursor, ligand, receptor, occupied, poised, active = (
    cell.stock(cytosol, name, U) for name in (
        "bdnf_ribosomes", "new_bdnf", "outside_bdnf_dimer", "surface_trkb_pairs",
        "bdnf_trkb_pairs", "poised_rps6kb1", "active_rps6kb1",
    )
)
translation = tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("bdnf_translation")
signal = TrophicSignal(precursor=precursor, ligand=ligand, receptor=receptor, occupied=occupied,
                       mtor=mtor, inhibitor=deptor, poised=poised, active=active, small=mature, marked=marked,
                       atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (translation, signal)
start: dict[Stock, Quantity] = {s: 0 * U for s in (engaged, precursor, ligand, receptor, occupied, poised, active)}
