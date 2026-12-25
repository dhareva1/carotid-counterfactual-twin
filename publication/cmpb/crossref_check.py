"""Fetch Crossref metadata for the manuscript references -> refs_crossref.json (no personal data sent)."""
import json, sys, time, urllib.parse, urllib.request
UA = {"User-Agent": "carotwin-refcheck/0.1"}
DOI = {
 "meiburger2021": "10.1016/j.ultrasmedbio.2021.03.022", "coorey2022": "10.1038/s41746-022-00640-7",
 "sel2024": "10.1161/JAHA.123.031981", "saizvivo2025": "10.1038/s41746-025-01676-1",
 "kamada2022": "10.1016/j.jjcc.2022.05.007", "sanchez2022": "10.1098/rsos.220638",
 "gornik2021": "10.1177/1358863X211011253", "lyras2021": "10.1371/journal.pone.0258047",
 "mancia2023": "10.1097/HJH.0000000000003480", "yin2024": "10.1186/s12889-024-17749-x",
 "johri2026": "10.1016/j.jacl.2025.10.069", "niederer2021": "10.1038/s43588-021-00072-5",
 "valensendstad2018": "10.1007/s13239-018-00374-2", "tong2023": "10.1088/1361-6579/acca5d",
 "prosperi2020": "10.1038/s42256-020-0197-y", "eck2016": "10.1002/cnm.2755",
 "arzani2022": "10.1007/s10439-022-02967-4", "viceconti2021": "10.1016/j.ymeth.2020.01.011",
 "paulson2024": "10.1177/0271678X241258701", "mccarthy1996": "10.1097/00000658-199609000-00006",
 "leung2016": "10.1017/cjn.2016.10", "tschiderer2023": "10.1161/JAHA.122.027657",
 "piesanen2023": "10.1016/j.pmedr.2023.102192", "eisenga2018": "10.1016/j.mayocp.2018.01.005",
 "kesmarky2008": "10.3233/CH-2008-1088", "uejima2020": "10.1038/s41371-019-0228-5",
 "wang2023": "10.3389/fphys.2022.1094743",
}
Q = {
 "corral2020": "The Digital Twin to enable the vision of precision cardiology Corral-Acero European Heart Journal 2020",
 "boileau2015": "A benchmark study of numerical schemes for one-dimensional arterial blood flow modelling Boileau 2015",
 "alastruey2008": "Lumped parameter outflow models for 1-D blood flow simulations Alastruey 2008 Journal of Biomechanics",
 "hoi2010": "Characterization of volumetric flow rate waveforms at the carotid bifurcations of older adults Hoi 2010",
 "celik2008": "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications Celik 2008",
 "saltelli2010": "Variance based sensitivity analysis of model output. Design and estimator for the total sensitivity index Saltelli 2010",
 "young1973": "Flow characteristics in models of arterial stenoses steady flow Young Tsai 1973 Journal of Biomechanics",
 "stergiopulos1992": "Computer simulation of arterial flow with applications to arterial and aortic stenoses Stergiopulos 1992",
 "grant2003": "Carotid artery stenosis: gray-scale and Doppler US diagnosis Society of Radiologists in Ultrasound Consensus Conference Grant 2003",
 "neff2005": "Neff 2005 Rofo flow volume internal carotid artery stenosis phase contrast MRI",
 "reneman2008": "Wall shear stress as measured in vivo: consequences for the design of the arterial system Reneman Hoeks 2008",
 "segers2009": "Amplification of the pressure pulse in the upper limb in healthy middle-aged men and women Segers 2009 Hypertension",
 "wangpayne2024": "Wang Payne 2024 cerebral autoregulation plateau meta-analysis Journal of Cerebral Blood Flow Metabolism",
 "wright2011": "Wright Hughes Ostchega 2011 mean systolic and diastolic blood pressure in adults aged 18 and over National Health Statistics Reports",
 "pries1992": "Blood viscosity in tube flow: dependence on diameter and hematocrit Pries Neuhaus Gaehtgens 1992",
 "deweerd2010": "Prevalence of asymptomatic carotid artery stenosis in the general population: an individual participant data meta-analysis de Weerd 2010 Stroke",
 "song2020": "Global and regional prevalence, burden, and risk factors for carotid atherosclerosis Song 2020 Lancet Global Health",
 "vanbuuren2011": "mice: Multivariate Imputation by Chained Equations in R van Buuren 2011",
 "menter1994": "Two-equation eddy-viscosity turbulence models for engineering applications Menter 1994",
 "nicoud1999": "Subgrid-scale stress modelling based on the square of the velocity gradient tensor Nicoud Ducros 1999",
 "varghese2007": "Direct numerical simulation of stenotic flows Part 1 steady flow Varghese 2007",
 "krejza2006": "Carotid artery diameter in men and women and the relation to body and neck size Krejza 2006 Stroke",
 "engelen2015": "Reference values for local arterial stiffness Part A carotid artery Engelen 2015 Journal of Hypertension",
 "mckay1979": "A comparison of three methods for selecting values of input variables in the analysis of output from a computer code McKay 1979",
 "sobol2001": "Global sensitivity indices for nonlinear mathematical models and their Monte Carlo estimates Sobol 2001",
 "holm1979": "A simple sequentially rejective multiple test procedure Holm 1979",
 "schafer2024": "Global sensitivity analysis with multifidelity Monte Carlo and polynomial chaos expansion for vascular haemodynamics Schafer Schiavazzi Hellevik Sturdy",
 "gates2018": "Gates 2018 wall shear stress echo particle image velocimetry Doppler ultrasound carotid",
 "spronck2021": "Spronck 2021 American Journal of Hypertension arterial stiffness pressure dependence",
 "pewowaruk2022": "Pewowaruk 2022 carotid artery stiffness MESA age",
 "lam2015": "Numba: a LLVM-based Python JIT compiler Lam Pitrou Seibert 2015",
 "virtanen2020": "SciPy 1.0: fundamental algorithms for scientific computing in Python Virtanen 2020",
 "weller1998": "A tensorial approach to computational continuum mechanics using object-oriented techniques Weller 1998",
 "ursino1997": "A simple mathematical model of the interaction between intracranial pressure and cerebral hemodynamics Ursino Lodi 1997",
 "rubin1987": "Multiple Imputation for Nonresponse in Surveys Rubin 1987",
 "pearl2009": "Causality: Models, Reasoning, and Inference Pearl 2009",
 "inker2021": "New Creatinine- and Cystatin C-Based Equations to Estimate GFR without Race Inker 2021",
 "brassard2021": "Brassard 2021 Physiological Reports cerebral autoregulation plateau",
 "farina2021": "Farina 2021 Journal of Biological Physics blood viscosity hematocrit",
}
def get(url):
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30) as r:
                return json.load(r)
        except Exception as e:
            err = e; time.sleep(2)
    return {"error": str(err)}
def slim(m):
    if not m or "error" in m: return m
    a = [f"{x.get('family','')}, {''.join(i[0]+'.' for i in x.get('given','').replace('-',' ').split())}" for x in m.get("author", [])]
    y = (m.get("published-print") or m.get("published-online") or m.get("issued") or {}).get("date-parts", [[None]])[0][0]
    return {"authors": a, "title": (m.get("title") or [""])[0], "journal": (m.get("container-title") or [""])[0],
            "volume": m.get("volume"), "issue": m.get("issue"), "pages": m.get("page") or m.get("article-number"),
            "year": y, "doi": m.get("DOI"), "type": m.get("type"), "publisher": m.get("publisher")}
out = {}
for k, d in DOI.items():
    out[k] = slim(get("https://api.crossref.org/works/" + urllib.parse.quote(d)).get("message"))
for k, q in Q.items():
    r = get("https://api.crossref.org/works?rows=3&query.bibliographic=" + urllib.parse.quote(q))
    out[k] = [slim(x) for x in r.get("message", {}).get("items", [])]
json.dump(out, open("refs_crossref.json", "w"), indent=1, ensure_ascii=False)
print("done", len(out))
