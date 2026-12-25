# -*- coding: utf-8 -*-
from docx import Document
from docx.oxml.ns import qn
from lxml import etree

d = Document(r"D:\KIRC_IJMS\submission_package\1_manuscript\manuscript_M2.docx")
t = d.tables[0]
grid = t._tbl.find(qn("w:tblGrid"))
print("grid cols:", [g.get(qn("w:w")) for g in grid.findall(qn("w:gridCol"))])
tcpr = t.rows[1].cells[0]._tc.get_or_add_tcPr()
tcw = tcpr.find(qn("w:tcW"))
print("cell0 tcW:", dict(tcw.attrib) if tcw is not None else None)
tblpr = t._tbl.tblPr
print(etree.tostring(tblpr, pretty_print=True).decode()[:1200])
