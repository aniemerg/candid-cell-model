"""MPP2 at clustered CADM1 holds DLG4 through its SH3 and guanylate kinase module.

UPB-P78352-Q14168 (UniProtKB 2026_04, Q14168 FUNCTION and SUBUNIT).
The entry describes MPP2 as a postsynaptic MAGUK scaffold that links
CADM1 to core postsynaptic density components: its PDZ domain binds
the CADM1 C-terminus and its SH3 and guanylate kinase-like module
binds DLG4 and DLGAP1. Every one of those statements is by similarity
to rat D3ZAA9 and mouse Q9WV34. The human reference on the record,
PMID 19665017 (Baumgartner 2009), supports MPP2 with SRC in
epithelial cells, cytoskeletal and membrane location, and negative
regulation of SRC. It does not test DLG4. So this module is a
borrowed rodent mechanism placed in a conditional neuronal context,
and is marked as such.

Consequence followed here, partner availability. MPP2 that has
reached clustered CADM1 tails takes one DLG4 from the mobile pool.
That DLG4 is then unavailable for NR2B retention in l08_dlg4, for
pairing with phospho-LLGL2 in l12_scribble and for the other GK and
PDZ clients that draw on it.

CADM1 tails act as a retained cue and are not consumed. FARP1 and
4.1B use the juxtamembrane FERM-binding motif of CADM1 and MPP2 uses
the C-terminal PDZ ligand, so occupancy by one need not exclude the
others. This reconciles cytoskeletal MPP2 with membrane DLG4 at the
CADM1 site. KCNN2 channel support, DLGAP1 binding and the SRC effect
are not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l12_farp1 import tails
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdhesionScaffold(Component):
    source = (
        "UniProt Q14168, by similarity to rodent MPP2. No affinities. "
        "Assumed: limiting arrival at 1/T with a 1 U half-response to "
        "clustered CADM1 tails and 4 T residence, the localization "
        "form of l01_ccdc68. One DLG4 per localized MPP2 at 1/(U T) "
        "with 2 T residence. MPP2 carrying DLG4 stays at the site. "
        "Homomultimers and avidity are not resolved."
    )
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    cue: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / T, nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    arrive = flow(source=mobile, target=local, rate=on * mobile * cue / (1 * U + cue),
                  publish_total=True)
    leave = flow(source=local, target=mobile, rate=off * local)
    bind = cycle(rate=binding * local * partner,
                 per_cycle=[move(1, local, held), spend(1, partner)], publish_extent=True)
    unbind = cycle(rate=release * held, per_cycle=[move(1, held, local), form(1, partner)])


mobile = cell.stock(cytosol, "mobile_mpp2", U)
local = cell.stock(cytosol, "cadm1_site_mpp2", U)
held = cell.stock(cytosol, "cadm1_site_mpp2_dlg4", U)
# DLG4 keeps the policy published in l08_dlg4. CADM1 tails are only read.
parts: tuple[Component, ...] = (
    AdhesionScaffold(mobile=mobile, local=local, cue=tails, partner=dlg4,
                     held=held).named("l12b_mpp2_dlg4_scaffold"),
)
# Compare NR2B retention and DLG4:phospho-LLGL2 pairing at equal DLG4 as
# MPP2 or clustered CADM1 varies. MPP2 total is mobile plus local plus held.
# Held adds one DLG4. A closed MPP2 pulse, absent by default.
start: dict[Stock, Quantity] = {mobile: 0 * U, local: 0 * U, held: 0 * U}
