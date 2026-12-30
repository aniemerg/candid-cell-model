"""P01178. Optional oxytocin-positive secretory compartment
sharing an external aliquot with surface OXTR. PMID 7228998
human plasma association and PMID 2005420 bovine noncovalent
complex motivate a mature co-packaged cohort. One neurophysin I
binding equivalent per mature oxytocin. No precursor cleavage
or dimer equilibria resolved.

At fixed loaded cargo compare OXTR occupancy and LNPEP processing
with different carrier release delays. Count hormone in granules,
external complex, free, receptor, internal and opened forms. Carrier
remains extracellular after release. Each primed unit holds one
exchangeable calcium until unbinding or fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_oxtr import ligand
from runs.contributions.l11_syt10 import Syt10Release, calcium, ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxytocinExocytosis(Syt10Release):
    source = (
        "Borrow l11_syt10 calcium-dependent fusion bookkeeping "
        "and surface SNARE scale. Unknown sensor, no assignment "
        "to SYT10. Assume one effective cargo pair per vesicle unit."
    )


class CarrierBinding(SkaPairing):
    source = (
        "Assume rapid post-release dilution, weak recapture "
        "0.1/(U T) and 1 T escape as for OXTR uptake. Do not "
        "transfer modified bovine monomer kinetics (PMID 7216623) "
        "to native human carrier."
    )


loaded, primed, delivered, complexed, carrier = states = tuple(
    cell.stock(cytosol, "oxt_" + name, U) for name in (
        "loaded_neurophysin1", "primed_neurophysin1", "fused_membrane",
        "outside_neurophysin1_complex", "outside_neurophysin1_free",
    )
)
parts: tuple[Component, ...] = (
    OxytocinExocytosis(ca=calcium, loaded=loaded, primed=primed, delivered=delivered,
                       released=complexed, ready=ready, cis=cis),
    CarrierBinding(first=ligand, second=carrier, pair=complexed, binding=0.1 / (U * T), off=1 / T),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(loaded))
