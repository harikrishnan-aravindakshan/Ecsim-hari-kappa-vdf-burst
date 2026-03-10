do for [t=0:20] {
  file = sprintf('data/filedsProc00_%06d.txt', t)
  set title 't='.t.'  Ephi'
  splot file u 1:2:6 w p pt 7 ps 0.4 , '' u 1:2:12 w p pt 7 ps 0.4
  pause -1 ""
}
do for [t=0:20] {
  file = sprintf('data/filedsProc00_%06d.txt', t)
  set title 't='.t.'  Br'
  splot file u 1:2:7 w p pt 7 ps 0.4 , '' u 1:2:13 w p pt 7 ps 0.4
  pause -1 ""
}
do for [t=0:20] {
  file = sprintf('data/filedsProc00_%06d.txt', t)
  set title 't='.t.'  Bz'
  splot file u 1:2:8 w p pt 7 ps 0.4 , '' u 1:2:14 w p pt 7 ps 0.4
  pause -1 ""
}
