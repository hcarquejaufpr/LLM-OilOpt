# Replica\u00e7\u00e3o N2 \u2014 an\u00e1lise de sensibilidade posterior

Resultados prim\u00e1rios preservados no commit 8fdc30a.
Compara\u00e7\u00e3o A/B original registrada no commit 9b3c003.

## Ocorr\u00eancias investigadas

- C-0fd0e0d559d93b2c (B):
  Diverg\u00eancia de FWIT de 0.0040076 em P4.
  Toler\u00e2ncia prim\u00e1ria de 0.001 mantida.

- C-894fd23ae3f06713 (A):
  Viola\u00e7\u00f5es de clipping, R, FOPT e FWIT em P2-P5.
  Classifica\u00e7\u00e3o original mantida.

- C-a51bc09a4a4e9e73 (A):
  Status OPTIMAL em mai\u00fasculas.
  Verifica\u00e7\u00e3o matem\u00e1tica complementar sem viola\u00e7\u00f5es em P1-P5.

- C-a1e70d6c4e04f310 (A):
  Execu\u00e7\u00e3o original bloqueada pelo filesystem somente leitura.
  Reexecu\u00e7\u00e3o isolada em c\u00f3pia grav\u00e1vel, sem altera\u00e7\u00e3o do c\u00f3digo original.
  Nenhuma viola\u00e7\u00e3o detectada em P1-P5.

## Limita\u00e7\u00f5es

An\u00e1lise posterior \u00e0 abertura A/B.
N\u00e3o substitui os resultados prim\u00e1rios.
N\u00e3o comprova optimalidade nem equival\u00eancia matem\u00e1tica global.
