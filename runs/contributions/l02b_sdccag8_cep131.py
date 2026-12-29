"""SDCCAG8 at the centrosome holds CEP131, so each partner is missing
from a site another route already draws on.

Measured. UniProt Q86SQ7 (2026_04) SUBUNIT lists a direct CEP131
(Q9UPN4) interaction, three experiments in IntAct, from Airik 2016
PLoS One, PubMed:27224062, "SDCCAG8 interacts with RAB effector
proteins RABEP2 and ERC1 and is required for Hedgehog Signaling".
The same record places SDCCAG8 at the distal ends of both centrioles
and reports that it stays at centrosomes throughout the cell cycle,
and that SDCCAG8 is required for ciliogenesis and Hedgehog signaling
in part by mediating centrosomal localization of RABEP2. The two
reported locations in the assignment reconcile without a transport
step: both proteins are centrosomal, and the contested pool below is
the satellite-accessible CEP131 that l12_cep131 already declares.

Inferred, and the replaceable part of this module: that a CEP131
molecule held on centrosomal SDCCAG8 is not simultaneously available
to the satellite routes. PubMed:27224062 reports the pairing and the
localization, not an occupancy measurement, and does not test whether
CEP131 and RABEP2 use overlapping surfaces on SDCCAG8. One shared
site pool is the simplest accounting that keeps both partners
conserved; separate, non-overlapping sites would weaken the RABEP2
arm and leave the CEP131 arm intact.

What changes over time: centrosomal SDCCAG8 sites and satellite
CEP131 pair up reversibly into one held stock, each unit holding one
of each, both returned on release.

What another component sees, by stock:

* runs.contributions.l12_cep131 owns satellite_accessible_cep131.
  Three routes already spend it, and every CEP131 held here is one
  they do not get: PCM1-BBS4 retention there (so more free satellite
  BBS4, the direction PMID 24550735 found when AZI1 was lost),
  CEP290-CEP131 installation on the PCNT core in
  runs.contributions.l01_pcnt_cep131, and CEP152 carriage to parent
  centrioles in runs.contributions.l01_cep131_cep152, whose own note
  already names this pool as the limiting carrier.
* runs.contributions.l12_sdccag8 owns centrosomal_sdccag8_sites and
  spends them to retain RABEP2. CEP131 bound here takes sites away
  from that retention, so this module lowers the centrosomal RABEP2
  that PubMed:27224062 ties to Hedgehog signaling. That file now
  carries the finite share policy its site pool needs, since this is
  its second consumer. The coupling runs both ways: a RABEP2 pulse
  releases CEP131 to the satellite routes.

Conditional on supply rather than on cell-cycle phase: the source
reports centrosomal SDCCAG8 through the whole cycle, so no phase gate
is added. Both stocks start absent, so the route is off until
l12_sdccag8 is given sites and l12_cep131 mobile CEP131.

No GLI or ciliary output is inferred here. The Hedgehog consequence in
the source is reached through RABEP2 availability only.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l12_cep131 import mobile
from runs.contributions.l12_sdccag8 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentriolarCapture(BAF45Binding):
    """One CEP131 per centrosomal SDCCAG8 site, returned on release."""

    source = (
        "PubMed:27224062 and UniProt Q86SQ7 SUBUNIT give a direct "
        "SDCCAG8-CEP131 interaction and distal-centriole SDCCAG8 "
        "residence; neither gives an affinity, a stoichiometry or a "
        "residence time. Assumed: one effective CEP131 site per "
        "SDCCAG8 unit, matching the one-RABEP2-per-unit assumption "
        "the same site pool already carries in l12_sdccag8. Borrowed: "
        "satellite capture 1/(U T) and release 0.5/T, the same "
        "scaffold scales reused from l07_esbaf45.BAF45Binding by "
        "l12_sdccag8, so CEP131 and RABEP2 compete on equal assumed "
        "encounter rates and any difference comes from supply, not "
        "from an affinity nobody measured. Whole-hepatocyte copy "
        "numbers do not fix either centrosomal pool, so none is used."
    )


held = cell.stock(cytosol, "centrosomal_sdccag8_cep131", U)
parts: tuple[Component, ...] = (
    CentriolarCapture(scaffold=sites, partner=mobile,
                      assembled=held).named("l02b_sdccag8_cep131_capture"),
)
# Owned here: the held pair only. The SDCCAG8 sites (l12_sdccag8), the
# satellite CEP131 pool and its share policy keep their owners. No
# synthesis or degradation is declared: neither partner has a
# Translation in this cell yet, and adding loss to a complex whose two
# free forms are owned elsewhere would double-count their turnover.
# Zero is a stated starting condition, not an unknown.
start: dict[Stock, Quantity] = {held: 0 * U}
