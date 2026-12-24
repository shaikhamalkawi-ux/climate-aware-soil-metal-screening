"""Download the public workbook from the original study; preserve attribution and validate hash."""
import urllib.request, pathlib, hashlib
url='https://raw.githubusercontent.com/shaikhamalkawi-ux/iron-factory-copper-screening/main/source/Iron%20Factory.xlsx'
p=pathlib.Path(__file__).resolve().parent/'Iron Factory.xlsx'
data=p.read_bytes() if p.exists() else urllib.request.urlopen(url,timeout=60).read()
assert hashlib.sha256(data).hexdigest()=='1f403f49d399643455cffaad47d4445dee8acfba40ca14b6452283bd9e7e6b8b'
p.write_bytes(data)
print('Verified public source workbook:',p.name)
