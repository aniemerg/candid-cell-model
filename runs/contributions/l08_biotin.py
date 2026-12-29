"""Human-GEM MAR00093. PMID 1636720, isolated rat liver
mitochondria, linear uptake over 0.012–30 µM with increased uptake
at lower external pH. Use an effective permeability for protonated
vitamin and rapid dissociation. Carrier identity unresolved. Avoid
assigning hepatocyte MCT1 totals to this membrane.

Compare cytosolic ACC2 and matrix PCCA loading after a biocytin
pulse with different matrix proton drive. Count free vitamin on
both sides plus HLCS-bound and transferred biotin. Spend one
gradient equivalent per inward step per GEM, restored on return,
with chemical protons buffered as in l10_respiration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_hlcs import biotin as local
from runs.contributions.l06_hlcs_acc2 import biotin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import gradient


class VitaminPassage(Component):
    source = (
        "Assume equal effective volumes, 224 nM/U as in both HLCS "
        "modules. Borrow 8 U drive scale from MPC, not a pH calibration. "
        "Assume equilibration on the order of HLCS activation at 0.25/T."
    )
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    exchange = parameter(0.25 / T, nonnegative=True)
    reference = parameter(8 * U, within=(0.001, 1000))
    enter = cycle(rate=exchange * cyt * drive / (drive + reference),
                  per_cycle=[move(1, cyt, matrix), spend(1, drive)], publish_extent=True)
    leave = cycle(rate=exchange * matrix * reference / (drive + reference),
                  per_cycle=[move(1, matrix, cyt), form(1, drive)], publish_extent=True)


parts: tuple[Component, ...] = (
    VitaminPassage(cyt=biotin, matrix=local, drive=gradient),
    # Cytosolic biotin keeps its one policy with its owner in
    # l06_hlcs_acc2, which already names it cytosolic_biotin_access.
    # A second share here duplicated both the policy and the name.
    Access(pool=local).named("matrix_biotin_access"),
)
start: dict[Stock, Quantity] = {}
