"""RE-909755. R-BAIBA from pyrimidine catabolism enters the matrix.

Reactome R-HSA-909755, in pyrimidine catabolism, takes
(R)-3-aminoisobutyric acid into the mitochondrion as a black box event,
citing PMID 10989446; the event was read from the queue record and the
paper was not. No transporter is named there.

Both pools are here with owners. l06_r_baiba holds the cytosolic acid
that thymine catabolism makes through DPYD and UPB1, and l03_agxt2
transaminates matrix R-BAIBA with pyruvate to methylmalonate
semialdehyde, which l03_aldh6a1 oxidizes toward propionyl-CoA and so to
the carboxylase of l10_propionyl. That matrix pool had no source: it
was an added pulse, so thymine carbon stopped at the cytosolic acid.

Here the acid crosses into the matrix, and the two pools move
oppositely.

Another component sees pyrimidine catabolism reach the matrix. Acid
that enters is transaminated by AGXT2, which takes matrix pyruvate that
PDC and the MPC exchanges also want and hands its nitrogen to alanine
for AARS2 and the SFXN1 return, while the semialdehyde carries the
carbon to ALDH6A1, propionyl-CoA and methylmalonyl-CoA. Acid that stays
outside remains with the cytosolic routes of l06_r_baiba.

Net entry only, with no carrier counted, no cost and no return, as the
event gives none: a zwitterion crossing without a named transporter is
the weakest part of this file, and a measured carrier should replace
it. The rate is assumed. The cytosolic acid rests at zero until
thymine catabolism supplies it, so the default cell is unchanged. One
molecule leaves the cytosol per molecule delivered. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_agxt2 import baiba as inside
from runs.contributions.l06_r_baiba import amino as outside
from runs.contributions.l09_turnover import Access


class BaibaUptake(Component):
    source = (
        "Reactome R-HSA-909755 for the uptake and its direction, with "
        "no transporter named. Assumed net entry at 0.5/T, half the "
        "sterol handoff of l06_terminal_sterol, since this acid is a "
        "zwitterion rather than a neutral lipid and is taken to cross "
        "less readily. No carrier, charge or nucleotide term."
    )
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=cyt, target=matrix, rate=entry * cyt, publish_total=True)


parts: tuple[Component, ...] = (
    BaibaUptake(cyt=outside, matrix=inside).named("l03b_r_baiba_uptake"),
    Access(pool=outside).named("l03b_cytosolic_r_baiba_access"),
)
# Both pools keep their declarations, starts and other policies with
# their owners in l06_r_baiba and l03_agxt2. Illustrative: run thymine
# catabolism and compare matrix methylmalonate semialdehyde, alanine and
# propionyl-CoA with the entry switched off.
start: dict[Stock, Quantity] = {}
