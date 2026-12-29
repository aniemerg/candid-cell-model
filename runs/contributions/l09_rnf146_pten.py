"""Tankyrase and RNF146 take PARylated PTEN out of PIP3 hydrolysis.

R-HSA-8948832 (Reactome release 99, Regulation of PTEN stability and
activity): RNF146 polyubiquitinates PARylated PTEN, citing PMID 25547115
(Li et al. 2015), where tankyrase poly-ADP-ribosylates PTEN and RNF146 then
ubiquitinates it for degradation, so the two act in series on the
phosphatase.

l07_tnks holds the tankyrase and RNF146 machinery, with AXIN as its client
and l09_blzf1_rnf146 adding Golgin45, and l09_stub1_pten and l09_mkrn1_pten
tag cytosolic PTEN through ubiquitin ligases alone. Add the PAR-directed
route with the same two equations: tankyrase binds free PTEN, adds two
ADP-ribose units from NAD, RNF146 docks on the polymer and passes one
package, and the shared proteasome of l09_turnover digests it.

So PTEN now has a third disposal route that competes with CHIP and MKRN1 for
the free phosphatase and with AXIN and Golgin45 for free RNF146, NAD and the
ubiquitin packages, and less PTEN leaves more PIP3 for the AKT branch that
reads it. Tankyrase and RNF146 start at zero, so the default cell is
unchanged.

The ADP-ribose stays with the retired cargo, as in l07_tnks, since no
glycohydrolase is built, and the PARG that would reverse it is not modeled.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_mir137 import protein
from runs.contributions.l07_tnks import (
    AxinCommitment, AxinRibosylation, ligase, nad, nicotinamide, tnks,
)
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PtenRibosylation(AxinRibosylation):
    source = (
        "PMID 25547115 names PTEN as a tankyrase substrate and RNF146 as "
        "the ligase that follows, with no site, chain length or rate. Reuse "
        "the AXIN equation and its assumed scales: 1/(U T) binding, 2 T "
        "residence and 0.5/(U T) per transfer of NAD, with two units for "
        "the shortest polymer that has an internal linkage."
    )


class PtenCommitment(AxinCommitment):
    source = (
        "Reuse the AXIN docking and transfer: 1/(U T) docking, 2 T residence "
        "and 1/(U T) transfer of one precharged package, which stands for "
        "the whole chain. Whether this route needs the PTEN to be free of "
        "the membrane is not resolved; the cytosolic pool is used."
    )


held, held_mono, mono, poly, docked, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "tnks_pten", "tnks_pten_mono_adpr", "pten_mono_adpr", "pten_di_adpr",
        "rnf146_pten_di_adpr", "tagged_pten_di_adpr", "proteasome_pten_di_adpr",
        "retired_pten_di_adpr",
    )
)
# Tankyrase, RNF146, NAD, the packages, the proteasome and free PTEN keep
# their declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    PtenRibosylation(enzyme=tnks, mobile=protein, held=held, held_first=held_mono, first=mono,
                     polymer=poly, substrate=nad,
                     product=nicotinamide).named("l09_tnks_ribosylates_pten"),
    PtenCommitment(ligase=ligase, client=poly, bound=docked, donor=donor,
                   tagged=tagged).named("l09_rnf146_tags_pten"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_par_pten"),
    Process(bound=busy, free=free, products=retired).named("l09_process_par_pten"),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (mono, "pten_mono_adpr"), (poly, "pten_di_adpr"), (docked, "rnf146_pten"),
    )),
)
# PTEN is conserved over the free pool, the ligase-held states of
# l09_stub1_pten and l09_mkrn1_pten, each state here and the retired units,
# which keep their two ADP-ribose equivalents and their ubiquitin package.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
