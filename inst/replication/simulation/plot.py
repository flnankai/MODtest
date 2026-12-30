"""Rebuild Figure S.2, the six-sample power comparison, from the archived ordinates."""
from pathlib import Path
import csv, sys, re
def read_csv(file):
    with Path(file).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
def power_curve(mod_file,ca_file,out):
    """Use Kim's unchanged ordinates from the submitted vector figure."""
    from reportlab.pdfgen.canvas import Canvas
    from reportlab.lib.colors import HexColor,white
    grid=[[0,1,1.8,2.2,2.6],[0,.5,1,1.5,2],[float('inf'),100,60,30,15]]
    def values(filename):
        r=read_csv(filename)
        assert len(r)==15
        z={(int(q['case'])-1,int(q['index'])):q for q in r}
        for (i,j),q in z.items():
            assert grid[i][j]==float(q['parameter']),q
            assert abs(int(q['rejections'])/1000.-float(q['power']))<1e-8
        return [[float(z[i,j]['power']) for j in range(5)] for i in range(3)]
    curves=[values(mod_file),values(ca_file),
            [[.051,.860,1,1,1],[.054,.099,.281,.698,.936],[.049,.047,.059,.056,.058]],
            [[.049,.849,1,1,1],[.050,.088,.124,.177,.202],[.049,.048,.053,.052,.051]]]
    names=['MOD','CA-MOD','KIMG','KIME']
    # Different patterns and symbols distinguish all four series even in monochrome.
    color=['#111111','#4A4A4A','#242424','#6B6B6B']
    dash=[[],[5,2],[1.9,1.9],[4,1.8,.7,1.8]]
    c=Canvas(str(out),pagesize=(465,174),invariant=1)
    c.setTitle('Power of MOD, CA-MOD, KIMG and KIME')
    c.setAuthor('')
    c.setLineCap(1)
    def label(x,y,text,size=8.25,font='Times-Roman',align='center',col='#131313'):
        c.setFont(font,size)
        c.setFillColor(HexColor(col))
        {'center':c.drawCentredString,'right':c.drawRightString,'left':c.drawString}[align](x,y,text)
    def line(x1,y1,x2,y2,col='#1F1F1F',w=.45):
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(w)
        c.line(x1,y1,x2,y2)
    def series(x,y,t,legend=False):
        c.setStrokeColor(HexColor(color[t]))
        c.setLineWidth(1.15 if t<2 else .9)
        c.setDash(dash[t])
        c.lines([(x[j-1],y[j-1],x[j],y[j]) for j in range(1,len(x))])
        c.setDash([])
        c.setFillColor(white if t in (1,2) else HexColor(color[t]))
        c.setLineWidth(.95 if t<2 else .75)
        for a,b in ([(sum(x)/2,y[0])] if legend else zip(x,y)):
            if t==0:c.circle(a,b,1.5,fill=1)
            if t==2:c.rect(a-2.15,b-2.15,4.3,4.3,fill=1)
            if t in (1,3):
                p=c.beginPath()
                if t==1:
                    p.moveTo(a,b+2.65)
                    p.lineTo(a-2.5,b-1.85)
                    p.lineTo(a+2.5,b-1.85)
                else:
                    p.moveTo(a,b+1.6)
                    p.lineTo(a-1.6,b)
                    p.lineTo(a,b-1.6)
                    p.lineTo(a+1.6,b)
                p.close()
                c.drawPath(p,stroke=1,fill=1)
    c.saveState()
    c.translate(8,96);c.rotate(90)
    label(0,0,'Power',9.5)
    c.restoreState()
    for i in range(3):
        origin=28+i*148
        base=44
        area=134
        height=109
        label(origin+area/2,163,['Mean shift','Covariance shift','Distribution shift'][i],10,'Times-Bold')
        for j in range(6):
            b=base+j*height/5
            line(origin,b,origin+area,b,'#CBCBCB' if j else '#1F1F1F',.34 if j else .5)
            if i==0:
                label(origin-3,b-2.6,'%0.1f'%(j/5),8,align='right')
        line(origin,base,origin,base+height)
        xx=[origin+6+(area-12)*(k/4 if i==2 else a/grid[i][-1]) for k,a in enumerate(grid[i])]
        for x,a in zip(xx,grid[i]):
            line(x,base,x,base-2)
            if a==float('inf'):label(x,base-11,'\u221e',9,'Symbol')
            else:label(x,base-11,'%g'%a,8)
        if i==2:label(origin+area/2,21,'Degrees of freedom',9)
        else:label(origin+area/2,21,'a',10,'Times-Italic')
        for t in (2,3,1,0):
            series(xx,[base+height*v for v in curves[t][i]],t)
    for t,x in enumerate([92,157,244,318]):
        series([x,x+21],[7,7],t,True)
        label(x+26,4,names[t],9.5,'Times-Roman','left',color[t])
    c.showPage()
    c.save()

if __name__=='__main__' and '--figure' in sys.argv:
    power_curve('MOD_Kim_Gamma.csv','CA_Kim_v9.csv','JBES_MOD_Kim_Power_v35.pdf')
    sys.exit()

