const { Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, PageBreak,
        ImageRun, Table, TableRow, TableCell, WidthType, BorderStyle } = require('docx');
const fs = require('fs'); const c = require('./content_v17.js');
const FONT = "Arial", SZ = 24, USABLE = 9360;
const FIGDIR = require('path').join(__dirname,'..','figures');

const P = (t, o = {}) => new Paragraph({
  children: [new TextRun({ text: String(t), font: FONT, size: o.size || SZ, bold: !!o.bold, italics: !!o.italics })],
  spacing: { after: o.after === undefined ? 120 : o.after, line: o.line || 360 },
  alignment: o.justify ? AlignmentType.JUSTIFIED : undefined,
  alignment: o.align || AlignmentType.LEFT, keepNext: !!o.keepNext });
const H = (t, lvl) => new Paragraph({
  children: [new TextRun({ text: t, font: FONT, size: lvl === 1 ? 28 : 26, bold: true })],
  spacing: { before: 240, after: 120 }, keepNext: true });
const img = (name, w, h) => new Paragraph({
  children: [new ImageRun({ type: "png", data: fs.readFileSync(`${FIGDIR}/${name}`),
    transformation: { width: w, height: h } })],
  spacing: { before: 180, after: 60 }, alignment: AlignmentType.CENTER });

function table(rows) {
  const ncol = rows[0].length;
  const colw = Array(ncol).fill(Math.floor(USABLE / ncol));
  return new Table({
    columnWidths: colw,
    rows: rows.map((r, ri) => new TableRow({
      tableHeader: ri === 0,
      children: r.map((cell, ci) => new TableCell({
        width: { size: colw[ci], type: WidthType.DXA },
        margins: { top: 60, bottom: 60, left: 80, right: 80 },
        borders: { top: { style: BorderStyle.SINGLE, size: 2 }, bottom: { style: BorderStyle.SINGLE, size: 2 },
                   left: { style: BorderStyle.NONE }, right: { style: BorderStyle.NONE } },
        children: [new Paragraph({
          children: [new TextRun({ text: String(cell), font: FONT, size: 20, bold: ri === 0 })],
          spacing: { after: 0, line: 276 } })] })) }))
  });
}

const b = [];
b.push(P(c.articleType, { bold: true, after: 60 }));
b.push(new Paragraph({ children: [new TextRun({ text: c.title, font: FONT, size: 28, bold: true })],
  spacing: { after: 180, line: 360 }, alignment: AlignmentType.CENTER }));
const auRuns = [];
c.authors.forEach((a, i) => {
  auRuns.push(new TextRun({ text: a[0], font: FONT, size: SZ }));
  if (a[1]) auRuns.push(new TextRun({ text: String(a[1]), font: FONT, size: SZ, superScript: true }));
  if (i < c.authors.length - 1) auRuns.push(new TextRun({ text: ", ", font: FONT, size: SZ }));
});
b.push(new Paragraph({ children: auRuns, spacing: { after: 140, line: 360 }, alignment: AlignmentType.CENTER }));
c.affiliations.forEach(a => b.push(P(a, { size: 20, after: 40 })));
b.push(P(/^Running title:/i.test(String(c.runningTitle)) ? String(c.runningTitle) : "Running title: " + c.runningTitle, { size: 20, after: 180 }));
b.push(H("Abstract", 1)); b.push(P(c.abstract, { justify: true }));
b.push(P((Array.isArray(c.keywords)?"Keywords: "+c.keywords.join("; "):String(c.keywords)), { size: 20, after: 180 }));

for (const s of c.sections.filter(Boolean)) {
  b.push(H(s.h, 1));
  (s.p || []).forEach(t => b.push(P(t)));
}

b.push(new Paragraph({ children: [new PageBreak()] }));
b.push(H("Figures", 1));
const figs = [["Figure1_decomposition.png", 548, 502, c.fig1], ["Figure2_score_comparison.png", 520, 420, c.fig2],
              ["Figure3_variance_sources.png", 560, 264, c.fig3], ["Figure4_sample_size.png", 548, 426, c.fig4],
              ["Figure5_measles_scores.png", 560, 269, c.fig5], ["Figure6_epitope_recovery.png", 548, 330, c.fig6]];
for (const [f, w, h, legend] of figs) {
  if (fs.existsSync(`${FIGDIR}/${f}`)) { b.push(img(f, w, h)); b.push(P(legend, { size: 20, after: 220 })); }
  else { b.push(P("[missing figure file: " + f + "]", { size: 20 })); b.push(P(legend, { size: 20, after: 220 })); }
}

b.push(new Paragraph({ children: [new PageBreak()] }));
b.push(H("Tables", 1));
for (const [t, rows] of [[c.table1Title, c.table1], [c.table2Title, c.table2], [c.table3Title, c.table3]]) {
  b.push(P(t, { bold: true, after: 80, keepNext: true })); b.push(table(rows)); b.push(P("", { after: 200 }));
}

b.push(new Paragraph({ children: [new PageBreak()] }));
for (const d of c.decl) { const h=Array.isArray(d)?d[0]:d.h; const body=Array.isArray(d)?[d[1]]:(d.p||[]); b.push(H(h,2)); body.forEach(t=>b.push(P(t))); }
b.push(H("References", 1));
c.refs.forEach(r => b.push(P(r, { size: 20, after: 60 })));

const doc = new Document({
  styles: { default: { document: { run: { font: FONT, size: SZ } } } },
  sections: [{ properties: { page: { size: { width: 12240, height: 15840 }, margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } }, children: b }]
});
Packer.toBuffer(doc).then(x => { fs.writeFileSync(require('path').join(__dirname,'..','build','Serrano-Ortega_Score_Choice.docx'), x); console.log('written', x.length); });
