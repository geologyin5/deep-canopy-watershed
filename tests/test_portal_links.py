from pathlib import Path
from html.parser import HTMLParser
import unittest
ROOT=Path(__file__).resolve().parents[1]
class Document(HTMLParser):
    def __init__(self,text):
        super().__init__();self.links=[];self.ids=[];self.current=[];self.feed(text)
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if "id" in a:self.ids.append(a["id"])
        if tag=="a" and "href" in a:
            self.links.append(a["href"])
            if a.get("aria-current")=="page":self.current.append(a["href"])
        if tag=="script" and "src" in a:self.links.append(a["src"])
        if tag=="link" and a.get("rel")=="stylesheet":self.links.append(a["href"])
class PortalLinks(unittest.TestCase):
    def test_navigation_and_local_links(self):
        pages=list(ROOT.glob("*.html"))
        self.assertGreaterEqual(len(pages),15)
        for page in pages:
            with self.subTest(page=page.name):
                doc=Document(page.read_text())
                self.assertEqual(doc.current,[page.name])
                self.assertIn("main-content",doc.ids)
                self.assertIn("references.html",doc.links)
                self.assertIn("catalogue.html",doc.links)
                self.assertIn("assets/navigation.js",doc.links)
                self.assertEqual(len(doc.ids),len(set(doc.ids)))
                for href in doc.links:
                    if href.startswith(("http:","https:","#","mailto:","data/")):continue
                    self.assertTrue((ROOT/href.split("#")[0]).exists(),href)
    def test_hero_is_local(self):
        self.assertTrue((ROOT/"assets/clear-lake-iss.jpg").read_bytes().startswith(b"\xff\xd8"))
