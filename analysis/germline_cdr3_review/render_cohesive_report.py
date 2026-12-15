"""Render the reviewed Markdown report as a linked, typeset PDF."""
import html
import json
import re
from pathlib import Path

from pypdf import PdfReader
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, KeepTogether

ROOT = Path(__file__).resolve().parents[2]
SOURCE = Path(__file__).resolve().parent / 'COHESIVE_RESEARCH_PLAN.md'
OUTPUT = ROOT / 'output/pdf/VHH_Germline_CDR3_Research_Plan.pdf'
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
FONT_DIR = Path('/Users/sasenefrem/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/pdfjs-dist/standard_fonts')
for family, file in [('Report','LiberationSans-Regular.ttf'),('Report-Bold','LiberationSans-Bold.ttf'),('Report-Italic','LiberationSans-Italic.ttf'),('Report-BoldItalic','LiberationSans-BoldItalic.ttf')]:
    pdfmetrics.registerFont(TTFont(family, str(FONT_DIR/file)))
pdfmetrics.registerFontFamily('Report',normal='Report',bold='Report-Bold',italic='Report-Italic',boldItalic='Report-BoldItalic')
NAVY = colors.HexColor('#102F43')
TEAL = colors.HexColor('#007A73')
styles = {
    'body': ParagraphStyle('body',fontName='Report',fontSize=10.1,leading=14.5,textColor=NAVY,spaceAfter=8),
    'h1': ParagraphStyle('h1',fontName='Report-Bold',fontSize=27,leading=31,textColor=NAVY,spaceAfter=16,keepWithNext=True),
    'h2': ParagraphStyle('h2',fontName='Report-Bold',fontSize=16,leading=20,textColor=NAVY,spaceBefore=20,spaceAfter=10,keepWithNext=True),
    'h3': ParagraphStyle('h3',fontName='Report-Bold',fontSize=12,leading=16,textColor=TEAL,spaceBefore=12,spaceAfter=7,keepWithNext=True),
    'cell': ParagraphStyle('cell',fontName='Report',fontSize=8.4,leading=11.3,textColor=NAVY),
    'th': ParagraphStyle('th',fontName='Report-Bold',fontSize=8.4,leading=11.3,textColor=colors.white),
    'bullet': ParagraphStyle('bullet',fontName='Report',fontSize=10.1,leading=14.5,textColor=NAVY,leftIndent=14,firstLineIndent=0,spaceAfter=8,bulletIndent=0),
}


def markup(s):
    s=s.replace('\u2011','-').replace('–','-').replace('—','-')
    tokens=re.compile(r'\[([^\]]+)\]\((?:<([^>]+)>|([^\)]+))\)|\*\*(.+?)\*\*|`([^`]+)`')
    result=[];end=0
    for m in tokens.finditer(s):
        result.append(html.escape(s[end:m.start()]))
        if m.group(1):
            url=m.group(2) or m.group(3)
            result.append(f'<link href="{html.escape(url,quote=True)}" color="#126B98">{html.escape(m.group(1))}</link>')
        elif m.group(4):result.append('<b>'+html.escape(m.group(4))+'</b>')
        else:result.append(html.escape(m.group(5)))
        end=m.end()
    result.append(html.escape(s[end:]));return ''.join(result)


def footer(canvas, doc):
    w,h=doc.pagesize
    canvas.saveState()
    canvas.setStrokeColor(colors.HexColor('#CAD6DF'));canvas.line(48,h-33,w-48,h-33)
    canvas.setFont('Report',8);canvas.setFillColor(colors.HexColor('#526474'))
    canvas.drawString(48,h-25,'VHH RESEARCH PROGRAMME  /  GERMLINE, ARCHITECTURE AND CDR3')
    canvas.drawString(48,27,'27 November 2026  |  Evidence + proposed analyses')
    canvas.drawRightString(w-48,27,str(doc.page))
    canvas.restoreState()


def main():
    lines=SOURCE.read_text().splitlines();story=[];i=0;content_width=516
    while i<len(lines):
        line=lines[i].strip()
        if not line:i+=1;continue
        if line.startswith('#'):
            level=len(line)-len(line.lstrip('#'))
            story.append(Paragraph(markup(line[level:].strip()),styles.get('h'+str(level),styles['h3'])))
            i+=1;continue
        if line.startswith('!['):
            m=re.match(r'!\[([^\]]*)\]\((.+)\)',line)
            path=Path(m.group(2));assert path.exists()
            iw,ih=ImageReader(str(path)).getSize();scale=min(content_width/iw,495/ih)
            story.append(Spacer(1,8));story.append(Image(str(path),width=iw*scale,height=ih*scale));story.append(Spacer(1,10))
            i+=1;continue
        if line.startswith('|'):
            rows=[]
            while i<len(lines) and lines[i].strip().startswith('|'):
                vals=[v.strip() for v in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r'[:\- ]+',v) for v in vals):rows.append(vals)
                i+=1
            n=len(rows[0]);assert all(len(r)==n for r in rows)
            if n==9: widths=[108,70,25,25,48,48,25,25,42]
            elif n==3: widths=[126,192,198]
            else: widths=[content_width/n]*n
            data=[[Paragraph(markup(c),styles['th'] if j==0 else styles['cell']) for c in row] for j,row in enumerate(rows)]
            t=Table(data,colWidths=widths,repeatRows=1,hAlign='LEFT')
            t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),NAVY),('VALIGN',(0,0),(-1,-1),'TOP'),
                ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.HexColor('#F0F5F7'),colors.white]),
                ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
                ('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),7),
                ('LINEBELOW',(0,0),(-1,0),.6,TEAL),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#DCE5EB'))]))
            story.append(Spacer(1,5));story.append(t);story.append(Spacer(1,11));continue
        bullet=None
        if line.startswith('- '):bullet='•';line=line[2:]
        elif re.match(r'^\d+\. ',line):
            m=re.match(r'^(\d+\.) (.*)',line);bullet=m.group(1);line=m.group(2)
        i+=1
        while i<len(lines) and lines[i].strip() and not re.match(r'^(#|\||!\[|- |\d+\. )',lines[i].strip()):
            line+=' '+lines[i].strip();i+=1
        story.append(Paragraph(markup(line),styles['bullet'] if bullet else styles['body'],bulletText=bullet))
    doc=SimpleDocTemplate(str(OUTPUT),pagesize=(612,792),leftMargin=48,rightMargin=48,topMargin=49,bottomMargin=47,
                          title='From germline ancestry to CDR3 architecture',author='VHH Designer research programme')
    doc.build(story,onFirstPage=footer,onLaterPages=footer)
    reader=PdfReader(str(OUTPUT));text='\n'.join(p.extract_text() or '' for p in reader.pages)
    for token in ['Stage 0','Stage 6','NbFold','S61 versus S65','3.02','IMGT106']:
        assert token in text,token
    checks={'pages':len(reader.pages),'words_extracted':len(text.split()),'link_annotations':sum(len(p.get('/Annots',[])) for p in reader.pages),
            'output':str(OUTPUT),'page_text_lengths':[len(p.extract_text() or '') for p in reader.pages]}
    (SOURCE.parent/'cohesive_pdf_verification.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(checks))


if __name__=='__main__':main()
