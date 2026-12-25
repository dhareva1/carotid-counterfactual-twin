"""refs.json (CSL-JSON) for the manuscript: Crossref metadata by DOI, plus the few items without a DOI."""
import json, time, urllib.request
UA = {"User-Agent": "carotwin-refcheck/0.1"}
DOI = dict(
 corral2020="10.1093/eurheartj/ehaa159", niederer2021="10.1038/s43588-021-00072-5", coorey2022="10.1038/s41746-022-00640-7",
 sel2024="10.1161/JAHA.123.031981", saizvivo2025="10.1038/s41746-025-01676-1", kamada2022="10.1016/j.jjcc.2022.05.007",
 wang2023="10.3389/fphys.2022.1094743", valensendstad2018="10.1007/s13239-018-00374-2", prosperi2020="10.1038/s42256-020-0197-y",
 sanchez2022="10.1098/rsos.220638", pearl2009="10.1017/CBO9780511803161", eck2016="10.1002/cnm.2755", schafer2024="10.1002/cnm.3836",
 viceconti2021="10.1016/j.ymeth.2020.01.011", arzani2022="10.1007/s10439-022-02967-4", lyras2021="10.1371/journal.pone.0258047",
 young1973="10.1016/0021-9290(73)90099-7", meiburger2021="10.1016/j.ultrasmedbio.2021.03.022", vanbuuren2011="10.18637/jss.v045.i03",
 rubin1987="10.1002/9780470316696", inker2021="10.1056/NEJMoa2102953", johri2026="10.1016/j.jacl.2025.10.069",
 deweerd2010="10.1161/STROKEAHA.110.581058", song2020="10.1016/S2214-109X(20)30117-0", tschiderer2023="10.1161/JAHA.122.027657",
 piesanen2023="10.1016/j.pmedr.2023.102192", eisenga2018="10.1016/j.mayocp.2018.01.005", kesmarky2008="10.3233/CH-2008-1088",
 pries1992="10.1152/ajpheart.1992.263.6.H1770", uejima2020="10.1038/s41371-019-0228-5", niu2013="10.1371/journal.pone.0067809",
 pewowaruk2022="10.1161/HYPERTENSIONAHA.121.18772", hoi2010="10.1088/0967-3334/31/3/002", yin2024="10.1186/s12889-024-17749-x",
 krejza2006="10.1161/01.STR.0000206440.48756.f7", boileau2015="10.1002/cnm.2732", alastruey2008="10.4208/cicp.2008.v4.p317",
 segers2009="10.1161/HYPERTENSIONAHA.109.133009", paulson2024="10.1177/0271678X241258701", wangpayne2024="10.1177/0271678X231210430",
 brassard2021="10.14814/phy2.14982", tong2023="10.1088/1361-6579/acca5d", mccarthy1996="10.1097/00000658-199609000-00006",
 wang2016="10.1017/cjn.2016.10", weller1998="10.1063/1.168744", menter1994="10.2514/3.12149", nicoud1999="10.1023/A:1009995426001",
 varghese2007="10.1017/S0022112007005848", celik2008="10.1115/1.2960953", stergiopulos1992="10.1016/0021-9290(92)90060-E",
 mckay1979="10.1080/00401706.1979.10489755", saltelli2010="10.1016/j.cpc.2009.09.018", sobol2001="10.1016/S0378-4754(00)00270-6",
 virtanen2020="10.1038/s41592-019-0686-2", lam2015="10.1145/2833157.2833162", mancia2023="10.1097/HJH.0000000000003480",
 grant2003="10.1148/radiol.2292030516", gornik2021="10.1177/1358863X211011253", neff2005="10.1055/s-2005-858288",
 reneman2008="10.1007/s11517-008-0330-2", gates2018="10.1016/j.ultrasmedbio.2018.02.013", engelen2015="10.1097/HJH.0000000000000654",
)
MANUAL = [
 {"id": "wright2011", "type": "report", "title": "Mean systolic and diastolic blood pressure in adults aged 18 and over in the United States, 2001–2008",
  "author": [{"family": "Wright", "given": "J.D."}, {"family": "Hughes", "given": "J.P."}, {"family": "Ostchega", "given": "Y."}, {"family": "Yoon", "given": "S.S."}, {"family": "Nwankwo", "given": "T."}],
  "collection-title": "National Health Statistics Reports", "number": "35", "publisher": "National Center for Health Statistics", "publisher-place": "Hyattsville, MD", "issued": {"date-parts": [[2011]]}},
 {"id": "holm1979", "type": "article-journal", "title": "A simple sequentially rejective multiple test procedure", "author": [{"family": "Holm", "given": "S."}],
  "container-title": "Scandinavian Journal of Statistics", "volume": "6", "issue": "2", "page": "65-70", "issued": {"date-parts": [[1979]]}},
 {"id": "asme2018", "type": "report", "title": "Assessing credibility of computational modeling through verification and validation: application to medical devices (V&V 40-2018)",
  "author": [{"literal": "ASME"}], "publisher": "American Society of Mechanical Engineers", "publisher-place": "New York", "issued": {"date-parts": [[2018]]}},
]
out = []
for k, d in DOI.items():
    for t in range(3):
        try:
            r = urllib.request.urlopen(urllib.request.Request(f"https://api.crossref.org/works/{d}/transform/application/vnd.citationstyles.csl+json", headers=UA), timeout=30)
            j = json.load(r); break
        except Exception as e:
            j = None; time.sleep(2)
    if j is None:
        print("FAILED", k, d); continue
    j = {kk: v for kk, v in j.items() if kk not in ("reference", "license", "link", "funder", "assertion", "relation", "subject", "abstract")}
    j["id"] = k
    out.append(j)
out += MANUAL
json.dump(out, open("refs.json", "w"), indent=1, ensure_ascii=False)
print(len(out), "references")
