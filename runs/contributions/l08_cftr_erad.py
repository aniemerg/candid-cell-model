"""Send CFTR that fails to fold to the VCP motor instead of the surface.

R-HSA-8866542 is VCP-driven retrotranslocation of misfolded CFTR, with
the lectin and derlin partners DERL3, ERLEC1, ERLIN2 and OS9 in the
complex. Both ends already exist in the cell and nothing joins them:
l01_dnaja1 carries the ER-immature CFTR cohort through DNAJA1 and HSPA8
to folding and COPII export and says in its own note that it omits
failed folding, while l09_vcp owns the active VCP-UFD1-NPL4 motor, the
ATP-driven extraction step and the handoff to the proteasome of
l09_turnover. This module owns the missing commitment: immature CFTR
that fails to fold, and its engagement with the motor.

Opposing changes. The ER-immature pool falls and the cytosolic
extracted-client pool rises; each engaged channel then occupies one
proteasome slot and leaves peptide equivalents. The limiting partner is
the motor, which is shared: every misfolded channel engaged is motor and
proteasome capacity not available to the K48-tagged clients of l09_vcp
or to ACTB turnover. The same draw also competes with folding for the
immature pool, so DNAJA1 and HSPA8 availability decide how much CFTR
ever reaches COPII and the l11_lmtk2 surface pool.

Not re-counted. The retrotranslocon partners the event names are owned
elsewhere (l02_derl3, l02_os9, l09_os9_nonglycan, l11_erlin_ring) and
their availability is absorbed into the single engagement coefficient
below rather than read again here; the hepatocyte copies and half-lives
in the packet for ERLEC1 and ERLIN2 belong to those owners. ATP is not
charged here either: l09_vcp already spends one budget unit per client
in its extraction cycle, and charging again would double the cost of the
same translocation. Ubiquitin transfer onto CFTR is likewise left with
the existing ERAD owners.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dnaja1 import client
from runs.contributions.l09_vcp import attached, motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FailedFolding(Component):
    source = (
        "P13569. Wild-type CFTR folds inefficiently and the majority of "
        "newly made protein is degraded by the ubiquitin-proteasome "
        "system before maturation (Ward and Kopito, J Biol Chem 1994, "
        "pulse-chase in heterologous cells; Ward, Omura and Kopito, Cell "
        "1995; Jensen et al., Cell 1995). The reported fractions come "
        "from overexpressing non-hepatocyte lines, so they are borrowed "
        "as a direction, not a measured rate: 2/T against the 1 T "
        "effective folding scale of l01_dnaja1 puts roughly two thirds of "
        "immature channels on this route at unit chaperone and ATP, which "
        "is the reported majority-degraded behaviour. The coefficient "
        "absorbs every unresolved step between synthesis and commitment, "
        "including recognition of the misfolded state, so a cohort with "
        "more chaperone or a lower failure coefficient keeps more "
        "channels. Commitment is irreversible here: no re-entry into "
        "folding from the committed state is modelled."
    )
    immature: Stock = reads_amount(U)
    misfolded: Stock = reads_amount(U)
    failure = parameter(2 / T, nonnegative=True)
    fail = cycle(rate=failure * immature, per_cycle=[move(1, immature, misfolded)],
                 publish_extent=True)


class MotorEngagement(Component):
    source = (
        "PMID 24685677 and PMID 19002207, the event's own references for "
        "VCP-dependent disposal of misfolded CFTR. Assume a bimolecular "
        "encounter with the active VCP-UFD1-NPL4 motor at the 1/(U T) "
        "scale the cell uses for adaptor and client contacts, with the "
        "motor read and retained: it is the catalyst, and l09_vcp spends "
        "the ATP. The channel becomes one motor-complex client "
        "equivalent, the unit l09_vcp counts, without resolving how many "
        "transmembrane segments or ubiquitin chains that takes."
    )
    misfolded: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    clients: Stock = reads_amount(U)
    engagement = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=engagement * motor * misfolded,
                   per_cycle=[spend(1, misfolded), form(1, clients)], publish_extent=True)


misfolded = cell.stock(cytosol, "cftr_er_misfolded", U)
parts: tuple[Component, ...] = (
    FailedFolding(immature=client, misfolded=misfolded).named("l08_cftr_failed_folding"),
    MotorEngagement(misfolded=misfolded, motor=motor,
                    clients=attached).named("l08_cftr_motor_engagement"),
)
# CFTR accounting: the immature pool of l01_dnaja1 now splits between
# chaperone capture and this route, and a committed channel is conserved
# over misfolded, the VCP client pool, the extracted pool, the occupied
# proteasome slot and its peptide equivalents. No new loss term: nothing
# leaves the balance except as peptides, which l09_turnover counts.
# Illustrative comparison, not a prediction: with the epithelial CFTR
# cohort supplied, vary DNAJA1 and read surface-unprimed channels against
# extracted clients and ACTB peptide output, which share the motor and
# the proteasome. Implemented without execution; no run has exercised it.
start: dict[Stock, Quantity] = {misfolded: 0 * U}
