from pathlib import Path
import re,itertools
p=Path('constants.h')
s=p.read_text()
c=Path('config.txt').read_text().rstrip()+'''

# Энергетические таблицы. Значения в десятых долях ккал/моль.
# Можно переопределить отдельные строки. Пропущенные берутся из constants.h.
# Строка задаётся целиком, целые числа разделяются пробелами.
# Стекинг (new). Суффикс — внешняя пара, столбцы — внутренняя.
#                            AU CG UG GU UA GC
'''
def row(name,vals):
 global c
 c+=f'energy.{name:<22} = '+ ' '.join(f'{v:>3}' for v in vals)+'\n'
for name,n in zip(['FreeEnergy','harpi_G','bulge_G','inter_G','Dangl_5_EndGain','Dangl_3_EndGain','MismatchGain'],[37,11,6,7,64,64,256]):
 body=s.split('inline constexpr int '+name+'[')[1].split('};')[0].split('=',1)[1]
 a=re.findall(r'-?\d+',re.sub(r'/\*.*?\*/|//[^\n]*','',body,flags=re.S))
 assert len(a)==n,(name,len(a))
 if n==37:
  for i,key in enumerate('AU CG UG GU UA GC other'.split()): row(name+'.'+key,a[i*6:i*6+6])
  c+='\n# Длина петли от 0. Шпилька (обе модели), выпячивание и внутренняя петля (new).\n# Для длин от 10, 6 и 7 соответственно действуют прежние формулы экстраполяции.\n'
 elif n<37: row(name,a)
 else:
  if n==256: c+='\n# MismatchGain (обе модели). Суффикс задаёт первые три индекса, столбцы — четвёртый.\n'
  else: c+='\n# '+name+' (new). Суффикс — пара, столбцы — висячий нуклеотид.\n'
  c+='# Порядок столбцов A C G U\n'
  for i,key in enumerate(itertools.product('ACGU',repeat=2 if n==64 else 3)): row(name+'.'+''.join(key),a[i*4:i*4+4])
 s=s.replace('inline constexpr int '+name+'[','inline int '+name+'[')
s=s.replace('    inline int FreeEnergy','    // Заполняются из config.txt до запуска OpenMP. Ниже значения по умолчанию.\n    inline int Asymmetry[4] = {4, 3, 2, 1};\n    inline int FreeEnergy')
p.write_text(s)
Path('config.txt').write_text(c+'\n# Штраф за асимметрию (new), меньшая сторона 1, 2, 3, 4 и более.\nenergy.Asymmetry = 4 3 2 1\n')
p=Path('energy_calculations.cpp')
p.write_text(p.read_text().replace('    static const int fun[4] = {4, 3, 2, 1};\n','').replace('ind * fun[num]','ind * Asymmetry[num]'))
