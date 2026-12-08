# Domande tipiche per l'orale (Ex. 11)

## Sul modello
1. Cosa rappresentano x, y, z? Come si arriva dal modello con k_x, k_y, k_z, K, γ alla forma rescalata? Quali parametri restano (α, n)?
2. Perché serve una retroazione *negativa*? Cosa succederebbe con un'attivazione?
3. Perché con una sola variabile o con due non ci sono oscillazioni? (Suggerimento: ricorda il polinomio caratteristico.)
4. Che ruolo ha n biologicamente? (cooperatività di legame)

## Sul codice
5. Perché LSODA? Cosa cambia con RK45? E con rtol più grande?
6. Come misuro l'ampiezza a tempi lunghi? Cosa succede vicino alla soglia?
7. Come cambia il grafico se cambio le condizioni iniziali?

## Previsioni (il docente cambia un parametro prima di lanciare)
8. Porto n da 12 a 6: oscillazioni? Perché? (n < 8 ⟹ mai.)
9. Raddoppio α a n fissato sopra la soglia: cambia l'ampiezza? il periodo?
10. Cambio la degradazione di x senza rescalare: cosa succede alla soglia?

## Modifiche dal vivo (esempi)
- aggiungere una quarta variabile nell'anello
- stampare il periodo
- sostituire il termine Hill con una repressione diversa
- cambiare il metodo di integrazione (Euler esplicito) e vedere cosa si rompe

## Domande dal resto del programma (non Cap. 5)
Preparati su: Michaelis-Menten (cap. 4), branching/PCR (cap. 6), crescita (cap. 7).
