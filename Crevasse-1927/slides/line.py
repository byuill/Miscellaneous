# PowerPoint draws "Perfect match" as a line; pptxgenjs cannot set that for one series of a scatter chart.
import sys,zipfile,shutil,re
f=sys.argv[1]; t=f+'.tmp'; n=0
with zipfile.ZipFile(f) as a, zipfile.ZipFile(t,'w',zipfile.ZIP_DEFLATED) as o:
    for i in a.infolist():
        d=a.read(i)
        if i.filename.startswith('ppt/charts/chart') and b'scatterChart' in d:
            s=d.decode(); k=s.rindex('<c:ser>'); h,z=s[:k],s[k:]
            z=z.replace('<a:ln><a:noFill/></a:ln>','<a:ln w="22225"><a:solidFill><a:schemeClr val="accent6"/></a:solidFill></a:ln>',1); z,c=re.subn(r'<c:marker>.*?</c:marker>','<c:marker><c:symbol val="none"/></c:marker>',z,count=1,flags=re.S); n+=c; d=(h+z).encode()
        o.writestr(i,d)
shutil.move(t,f); assert n==1
