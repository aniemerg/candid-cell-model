"""R-HSA-8848053. A lysosomal ABCA5 cohort moves cholesterol out to the ER.

Reactome has ABCA5 (Q8WWZ7) transport cholesterol from the lysosomal lumen
to the cytosol. UniProt places the protein in the Golgi, lysosome and late
endosome membranes, by similarity to the mouse and rat proteins, and notes
a possible role in the processing of autolysosomes. PMID 24831815 (DeStefano
et al. 2014, abstract read, keratinocytes from congenital generalized
hypertrichosis terminalis patients) is the functional support: losing ABCA5
reduces lysosome function and leaves autophagosomes, their cargo and
endolysosomal cholesterol piled up. PMID 12504089 (Petry et al. 2003,
abstract read) is the cloning paper and gives the full-transporter domain
arrangement and a half-transporter splice variant, but no transport assay.

l09_abca5 has only the surface cohort of this transporter, exposing
cholesterol to HDL in a loaded macrophage. Nothing acted on lysosomal
cholesterol from the lumenal side: the sterol freed there by LIPA (l11_msr1)
left only through NPC1 and NPC2, which fill the limiting membrane pool of
l11_stard3, and otherwise sat in LYCHOS complexes or went to the outer
mitochondrial membrane through STARD3.

Opposing changes. The lysosomal free cholesterol pool falls and the ER pool
of l02_sc5d rises, one sterol each way per ATP spent, with the ADP and
phosphate going to the shared pools. What uses the delivered sterol: SOAT1
esterification, the SCAP and SREBP steps that read ER sterol, ORP2 and the
ER-to-lysosome OSBP route of l08_lysosomal_osbp, which runs the other way,
so a high ER pool pushes sterol back. The carrier is retained and recycles
at once. What sees less lumenal sterol: LYCHOS and its GATOR1 reading, the
NPC route, and STARD3 delivery to the mitochondrion, so this is a second
exit that competes with all of them.

Not represented: whether the Golgi pool is the same molecules, direction
reversal, and any lipid other than cholesterol. The half-transporter variant
is not resolved. The autolysosome processing that the patient keratinocytes
show is wider than one transport step and is not claimed here.

The lysosomal cohort starts at zero and lumenal cholesterol needs a
lipoprotein pulse, so the default cell is unchanged. Supply oxidized LDL and
compare ER cholesterol, esterification and LYCHOS occupancy with the cohort
present or absent. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_msr1 import sterol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LumenalSterolExport(Component):
    source = (
        "R-HSA-8848053 for the reaction and direction, PMID 24831815 for the "
        "direction in cells; no rate or affinity is reported for either. "
        "Borrow the 0.5/(U U T) ATP-dependent step of the surface transporter "
        "in l09_abca5, itself borrowed from ABCG4, and keep its one ATP per "
        "sterol, which is bookkeeping on GO:0034041 and not a measured "
        "coupling. Assume delivery straight to the ER-accessible pool with no "
        "intermediate carrier, and a transporter that is kept and reused."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(rate=turnover * carrier * lumen * atp,
                   per_cycle=[move(1, lumen, delivered), move(1, atp, adp), form(1, phosphate)],
                   publish_extent=True)


# Lumenal cholesterol keeps its policy in l09_lychos, the ER pool its
# partition in l10_sult2b1, and ATP, ADP and phosphate their own owners.
carrier = cell.stock(lysosome, "lysosomal_abca5", U)
parts: tuple[Component, ...] = (
    LumenalSterolExport(carrier=carrier, lumen=sterol, delivered=cholesterol, atp=atp_c,
                        adp=adp_c, phosphate=phosphate_c).named("l09_abca5_lumenal_export"),
    synthesis(carrier, 0 * U / T, source="Optional lysosome-membrane cohort, separate from the surface one."),
    degradation(carrier, 0.05 / T, source="Borrow the 20 T surface ABCA5 lifetime of l09_abca5."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
