"""PRR14 can retain an HP1alpha-marked tail at the nuclear periphery.

Q9BWN1, PMID 24209742. Human microscopy and association data support
HP1 and lamina tethering. Test ordered capture in an interphase pulse
following the reported HP1-first reassembly. Model peripheral lamin A
contact equivalents from SUN2 as available on the nuclear face of the
same boundary. Their cytosol grouping in the cable model does not
imply cytoplasmic lamin transfer. Shared capacity with SUN2 is an
assumption about crowding, not evidence of identical binding surfaces.

At equal K9me3, ASB7 and lamin inputs vary PRR14. Follow peripheral
occupancy, HP1 remaining for ASB7 and SUV39H1 turnover. Exclude
simultaneous ASB7 contact and require unpinning before HP1 release.
Both PRR14 complexes retain one HP1alpha and one K9me3, only tethered
retains a lamin contact. No direct transcription effect assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l01_sun2 import lamin
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb2 import bound_a
from runs.nuclear_inventory import cell, nucleus


class PrrContact(NucleosomeContact):
    source = "PMID 24209742. Borrow HP1 1/(U T) capture and 2 T dwell, SUN2 exchange for lamina."


prr, pair, tethered = (
    cell.stock(nucleus, k, U) for k in ("free_prr14", "prr14_hp1a_k9me3", "peripheral_prr14_hp1a_k9me3")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (prr, pair, tethered)}
parts: tuple[Component, ...] = (
    pt.synthesis(prr, 0 * U / T, source="Optional nuclear PRR14 pulse."),
    pt.degradation(prr, 0.1 / T, source="Assume 10 T unbound lifetime."),
    PrrContact(reader=prr, free=bound_a, bound=pair).named("prr14_hp1_capture"),
    PrrContact(reader=pair, free=lamin, bound=tethered, association=0.6 / (U * T),
               release=0.2 / T).named("prr14_lamina_capture"),
    *(RemodelerAccess(pool=s).named(f"prr14_access_{i}") for i, s in enumerate((prr, pair, lamin))),
)
