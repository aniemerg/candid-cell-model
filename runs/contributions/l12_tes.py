"""Q9UGI8 and PMID 18158903. TES LIM3 occupies the Mena EVH1
ligand pocket. Select vinculin as an alternative docking partner,
using its PXN:ACTB tether as the available focal adhesion cohort.
Compare vinexin recruitment at fixed Mena and variable accessible
TES. Masked and localized each retain one Mena binding unit.
Localized also holds one PXN, VCL and polymer ACTB. Exclude VASP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pxn_vcl import tether
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MenaContact(BAF45Binding):
    source = (
        "Approximate one accessible EVH1 per recruitment unit. "
        "Assume alternative occupancy and release before tether "
        "loss or vinexin capture. Match actin tether 1/(U T) "
        "association and 2 T residence for both contacts."
    )


tes, mena, masked, localized = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("accessible_testin", "available_mena_evh1", "tes_mena", "pxn_vcl_actb_mena")
)
parts: tuple[Component, ...] = (
    MenaContact(scaffold=mena, partner=tes, assembled=masked).named("tes_mena_capture"),
    MenaContact(scaffold=mena, partner=tether, assembled=localized).named("vcl_mena_capture"),
    Access(pool=mena).named("mena_evh1_access"),
    # l02_actl7a_tes_mena binds the Tes:Mena pair as well.
    Access(pool=masked).named("tes_mena_access"),
    Access(pool=tes).named("free_testin_access"),
    synthesis(tes, 0 * U / T, source="Optional exposed testin pulse with stable Mena."),
    degradation(tes, 0.05 / T, source="Assume free lifetime ten EVH1 residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
