const { Document, Packer, Paragraph, TextRun, AlignmentType, PageOrientation } = require('docx');
const fs = require('fs');
const L = require('./letter.js');
const F = "Arial", SZ = 24;                 // Arial 12 pt
const p = (text, opts = {}) => new Paragraph({
  spacing: { before: opts.before ?? 0, after: opts.after ?? 160, line: 276 },
  alignment: opts.align ?? AlignmentType.LEFT,
  children: [new TextRun({ text, font: F, size: SZ, bold: !!opts.bold })]
});
const kids = [];
kids.push(p(L.date, { after: 240 }));
L.to.forEach(line => kids.push(p(line, { after: 0 })));
kids.push(p("", { after: 200 }));
kids.push(p(L.subject, { bold: true, after: 240 }));
L.body.forEach(t => kids.push(p(t, { after: 200 })));
const doc = new Document({
  styles: { default: { document: { run: { font: F, size: SZ } } } },
  sections: [{
    properties: { page: { size: { width: 12240, height: 15840 }, margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
    children: kids
  }]
});
Packer.toBuffer(doc).then(b => { fs.writeFileSync(require('path').join(__dirname,'..','build','Cover_letter_Frontiers_Immunology.docx'), b); console.log('written', b.length); });
