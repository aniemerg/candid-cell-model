"""O75443. Surface-tethered TECTA collects collagen and releases it
as a layer that CEACAM16 can hold.

PMID 31807709, PMC6881170 (Kim 2019): GPI-tethered TECTA keeps
secreted tectorial membrane components at the apical surface. Without
it collagen fibrils aggregate randomly and fail to recruit matrix
glycoproteins. A transmembrane, non-releasable form leaves one
collagen layer on the surface that never becomes multilayered, so a
layer is released as the next is laid down. The abstract names no
protease. PMID 21368133 (Zheng 2011): secreted CEACAM16 binds TECTA
and sits where the tectorial membrane meets the tallest outer hair
cell stereocilia. Directions only, no rates.

Follow the partner. GPI-linked TECTA leaves the ER on shared COPII
and reaches the apical face as in l02_tectb. There it reversibly
holds one matrix type II collagen unit from l02_col2a1, withdrawing
it from cochlin, integrin and collagenase contacts. Release moves the
loaded layer into the matrix sheet. The sheet then pairs with the same
soluble CEACAM16 that protects TECTB, so TECTA load changes TECTB
retention in l02_tectb. The paired sheet is the stereocilia-facing
unit. Hair-bundle mechanics are not modeled.

Compare sheet, paired sheet, retained TECTB and free collagen II at
matched inputs with release at its default and at zero (the
transmembrane case), and with and without CEACAM16. Bare TECTA
released without collagen is assumed to leave the patch like
unretained TECTB. All pools start empty. A cochlear supporting cell
cohort is set by the scenario. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_tectb import TectorinRelease, delivery, partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SurfaceCollagenCapture(SkaPairing):
    source = (
        "PMID 31807709. Assumed: one type II collagen unit per tethered "
        "TECTA, 1/(U T) capture and 2 T residence, the pairing scale "
        "used for TECTB. Types IX and XI and other glycoproteins are "
        "permissive. No measured affinity."
    )


class SheetAttachment(SkaPairing):
    source = (
        "PMID 21368133 coimmunoprecipitation and colocalization. Borrow "
        "the TECTB and CEACAM16 1/(U T) association and 2 T residence. "
        "Assumed: one CEACAM16 binding equivalent per released layer "
        "unit. CEACAM16 oligomerization unresolved."
    )


alpha, membrane = delivery("gpi_tecta", "apical")
layer, outside, sheet, attached, stub = states = tuple(cell.stock(cytosol, label, U) for label in (
    "apical_tecta_collagen_ii", "outside_tecta", "tectorial_tecta_collagen_ii",
    "tectorial_tecta_collagen_ii_ceacam16", "apical_tecta_anchor_remnant",
))
parts: tuple[Component, ...] = (
    *membrane,
    Access(pool=alpha[-1]).named("l02b_apical_tecta_access"),
    Access(pool=layer).named("l02b_apical_tecta_layer_access"),
    SurfaceCollagenCapture(first=alpha[-1], second=fibril,
                           pair=layer).named("l02b_tecta_collagen_capture"),
    # Borrow the TECTB 2 T surface residence for both tethered forms.
    # The cleaving enzyme and anchor remnant are not assigned.
    TectorinRelease(tether=alpha[-1], outside=outside, stub=stub).named("l02b_tecta_release"),
    TectorinRelease(tether=layer, outside=sheet, stub=stub).named("l02b_tecta_layer_release"),
    SheetAttachment(first=sheet, second=partner[-1],
                    pair=attached).named("l02b_tecta_ceacam16_attachment"),
    degradation(outside, 0.1 / T, source="Assume unretained TECTA leaves the patch as for TECTB."),
)
# Layer, sheet and attached each hold one TECTA and one collagen II
# unit. Attached adds one CEACAM16. One remnant per released chain.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*alpha, *states)}
