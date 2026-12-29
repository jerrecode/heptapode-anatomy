import json,re
s=open('Heptapod-V60.html').read()
h,end=json.JSONDecoder().raw_decode(s.split('const H=',1)[1])
p=h['parts']
if __name__=='__main__':
 print(h.keys(),h['systems'],h['mats'])
 for pat in ['atrium|ventricle|aorta|cava','foot |toe 1 .*stem','lung 1|sac 1|pulmonary']:
  print([(x[0],h['systems'][x[1]],*x[5:9]) for x in p if re.search(pat,x[0],re.I)][:8])
