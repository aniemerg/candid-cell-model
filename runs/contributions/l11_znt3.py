"""Synaptic zinc loading shares vesicular proton recovery with VGLUT1.

In a zinc-positive glutamatergic cohort compare glutamate loading and
V-ATPase use during a finite zinc pulse. Count one zinc and two
displaced lumenal protons per transport. The existing vesicle acid
and cytosolic Zn access rules cover both competing demands.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_vglut1 import vesicle, acid, displaced
from runs.contributions.l08_zinc import mobile, ZincAntiport
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VesicularZinc(ZincAntiport):
    source = (
        "Q99726 RHEA:72627 PMID 17349999. Model a ZnT3-positive "
        "synaptic vesicle subset. Borrow ZnT4 low-load forward law "
        "and initial 1/T zinc removal at 2 U acid and 1 U active "
        "transporter. Hold voltage and counterions permissive. "
        "No direct modulation of VGLUT1 or post-release effects."
    )


active = cell.stock(vesicle, "active_znt3", U)
stored = cell.stock(vesicle, "vesicular_zinc", U)
parts: tuple[Component, ...] = (
    VesicularZinc(carrier=active, mobile=mobile, stored=stored, acid=acid, displaced=displaced),
    synthesis(active, 0 * U / T, source="Optional vesicular ZnT3 pulse."),
    degradation(active, 0.1 / T, source="Borrow VGLUT1 10 T mean residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, stored: 0 * U}
