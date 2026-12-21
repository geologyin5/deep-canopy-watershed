"""Apply shared BayouWatch branding to staged public HTML, never research archives."""
import argparse
import re
from pathlib import Path

OLD_MARK='<span class="mark">DC</span><span>DeepCanopy <small>Studio / Watershed Observatory</small></span>'
NEW_MARK='<span class="mark">BW</span><span>BayouWatch <small>Houston Ecosystem Observatory</small></span>'
LINK='<a href="comparative.html">Amazon–Texas comparison</a>'

def brand(text,name):
    text=text.replace(OLD_MARK,NEW_MARK).replace("© DeepCanopy Studio · Watershed Observatory","© DeepCanopy Studio · BayouWatch")
    text=re.sub(r"(<title>[^<]*?) \| (?:DeepCanopy Studio|DeepCanopy Watershed)(</title>)",r"\1 | BayouWatch\2",text,count=1)
    navlink=LINK if name!="comparative.html" else '<a href="comparative.html" aria-current="page">Amazon–Texas comparison</a>'
    if 'href="comparative.html"' not in text:
        text=text.replace('<a href="validation.html">Field evidence & validation</a>','<a href="validation.html">Field evidence & validation</a>'+navlink,1)
        if 'href="comparative.html"' not in text:
            text=text.replace('<a href="validation.html" aria-current="page">Field evidence & validation</a>','<a href="validation.html" aria-current="page">Field evidence & validation</a>'+navlink,1)
    if name=="index.html":
        text=text.replace("<title>Watershed Observatory | BayouWatch</title>","<title>BayouWatch | Houston Ecosystem Observatory</title>")
        text=text.replace("DEEPCANOPY STUDIO · CLEAR CREEK &amp; GALVESTON BAY","HOUSTON ECOSYSTEM OBSERVATORY · CLEAR CREEK &amp; GALVESTON BAY")
        text=text.replace("<h1>Every landscape has a history.</h1>","<h1>BayouWatch</h1>")
        text=text.replace("How does vegetation withstand environmental change? Explore original research on disturbance, resistance and ecological memory, developed in the Amazon and tested in Texas.","A DeepCanopy Studio research initiative investigating environmental disturbance, resistance and recovery across the Houston region and the Amazon.")
        text=text.replace('<a class="text-link" href="https://observatory.deepcanopystudio.com/">Visit the Amazon Observatory ↗</a>','<a class="text-link" href="comparative.html">Explore comparative ecosystem research →</a> · <a class="text-link" href="https://observatory.deepcanopystudio.com/">Amazon Observatory ↗</a>')
    return text

def main():
    p=argparse.ArgumentParser();p.add_argument("--site",type=Path,required=True);a=p.parse_args()
    for f in a.site.glob("*.html"):
        raw=f.read_text(encoding="utf-8");new=brand(raw,f.name)
        if raw!=new:f.write_text(new,encoding="utf-8")
    print("BayouWatch staged branding complete")
if __name__=="__main__":main()
