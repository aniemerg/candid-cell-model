"""Compare fascin marking and free DAG at matched cortical PRKCA.
Count one DAG per loaded kinase and one PIP2 with two syndecans
per recruited kinase. Neither lipid is consumed during catalysis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fscn1 import FascinMark, kinase, free, marked, atp_c, adp_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l06_sdc4_pip2 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalRecruitment(TransContact):
    source = (
        "R-HSA-2750187 PMID 9115237 SDC4:PIP2 potentiation of PKC "
        "alpha. Assume free cortical activity under permissive Ca and "
        "phosphatidylserine with one exchangeable DAG site. Resolve "
        "DAG capture then dimer engagement. Assume 1/(U T) binding, "
        "2 T residence and reverse release before kinase loss."
    )


class RecruitedFascinMark(FascinMark):
    source = (
        "Apply l01_fscn1 Ser39 transfer to recruited cortical enzyme. "
        "Assume unchanged 1/(U² T) activity with DAG and twofold "
        "enhancement upon syndecan engagement. Other targets require "
        "release in this local comparison."
    )


loaded = cell.stock(cytosol, "cortical_prkca_dag", U)
local = cell.stock(cytosol, "sdc4_pip2_prkca_dag", U)
parts: tuple[Component, ...] = (
    Access(pool=kinase).named("cortical_prkca_access"),
    Access(pool=loaded).named("prkca_dag_access"),
    Access(pool=pair).named("sdc4_dimer_pip2_access"),
    CorticalRecruitment(receptor=kinase, sites=dag, occupied=loaded).named("prkca_dag"),
    CorticalRecruitment(receptor=loaded, sites=pair, occupied=local).named("sdc4_prkca"),
    RecruitedFascinMark(kinase=loaded, free=free, marked=marked, atp=atp_c, adp=adp_c).named("dag_fascin"),
    RecruitedFascinMark(kinase=local, free=free, marked=marked, atp=atp_c, adp=adp_c,
                        activity=2 / (U*U*T)).named("sdc4_fascin"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, local: 0 * U}
