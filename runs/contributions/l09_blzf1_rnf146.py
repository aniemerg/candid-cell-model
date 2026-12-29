"""Tankyrase and RNF146 retire Golgin45, which costs the Golgi its GRASP55 bridges.

Q9H2G9, PMID 21478859 (Zhang et al. 2011, Nat Cell Biol, cultured human cells
and proteomics): RNF146 binds poly(ADP-ribose) through its WWE domain and
promotes degradation of PARsylated proteins, and BLZF1 and CASC3 were found
as further substrates targeted by tankyrase and RNF146 for degradation. The
UniProt PTM lines read: ADP-ribosylated by TNKS and TNKS2, recognized by
RNF146 and then ubiquitinated, leading to its degradation.

l07_tnks holds the AXIN branch of this machinery and l09_rnf146_tnks the
tankyrase self-marking branch. Add Golgin45 as the third client, with the
same ribosylation and commitment equations: tankyrase binds free cisternal
Golgin45 of l09_blzf1, adds two ADP-ribose units from NAD, RNF146 docks on
the polymer and passes one package, and the shared proteasome digests it.

So a tankyrase pulse now takes Golgin45 out of the GRASP55 seeding and
bridging of l08_gorasp2, which lowers the stacked contacts that carry
interior cargo, and it competes with AXIN and marked tankyrase for the same
free RNF146, NAD and ubiquitin packages. Tankyrase and RNF146 start at zero,
so the default Golgi keeps only the basal Golgin45 loss of l09_blzf1, which
now stands for the routes needing no ligase.

Compare Golgi bridges and mobile AXIN at equal tankyrase across RNF146
supply. ADP-ribose stays with the retired cargo, as in l07_tnks, since no
glycohydrolase is built. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_tnks import (
    AxinCommitment, AxinRibosylation, ligase, nad, nicotinamide, tnks,
)
from runs.contributions.l09_blzf1 import free as golgin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolginRibosylation(AxinRibosylation):
    source = (
        "PMID 21478859 names BLZF1 as a tankyrase and RNF146 substrate "
        "but reports no site, chain length or rate. Reuse the AXIN "
        "equation and its assumed scales: 1/(U T) binding, 2 T residence "
        "and 0.5/(U T) per transfer of NAD, with two units standing for "
        "the shortest polymer that has an internal linkage. Assume only "
        "free cisternal Golgin45 is exposed, since the GRASP55 seed and "
        "bridge hold the same surface, and that TNKS1 and TNKS2 are "
        "interchangeable here, as the paper used both."
    )


class GolginCommitment(AxinCommitment):
    source = (
        "Reuse the AXIN docking and transfer equation and its assumed "
        "1/(U T) docking, 2 T residence and 1/(U T) transfer of one "
        "package. Whether the Golgi membrane limits access to the "
        "cytosolic ligase is unknown, not zero, and is not modeled."
    )


held, held_mono, mono, poly, docked, tagged, occupied, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "tnks_golgin45", "tnks_golgin45_mono_adpr", "golgin45_mono_adpr", "golgin45_di_adpr",
        "rnf146_golgin45_di_adpr", "tagged_golgin45_di_adpr", "proteasome_golgin45_di_adpr",
        "retired_golgin45_di_adpr",
    )
)
# Tankyrase, RNF146, NAD, the packages and Golgin45 itself keep their
# declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    GolginRibosylation(enzyme=tnks, mobile=golgin, held=held, held_first=held_mono, first=mono,
                       polymer=poly, substrate=nad,
                       product=nicotinamide).named("l09_tnks_ribosylates_golgin45"),
    GolginCommitment(ligase=ligase, client=poly, bound=docked, donor=donor,
                     tagged=tagged).named("l09_rnf146_tags_golgin45"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("l09_deliver_golgin45"),
    Process(bound=occupied, free=free, products=retired).named("l09_process_golgin45"),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (mono, "golgin45_mono_adpr"), (poly, "golgin45_di_adpr"), (docked, "rnf146_golgin45"),
    )),
)
# Golgin45 is conserved over the cisternal pool, the GRASP55 seed of
# l09_blzf1, each held or modified state here and the retired units, which
# keep their two ADP-ribose equivalents and their ubiquitin package.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
