# Métodos

> Rascunho para o relatório. Os números vêm de `resultados/6_analise/numeros_do_estudo.csv`
> e foram conferidos contra o banco em 02/12/2026. Quando os dados forem gerados de novo,
> confira este texto antes de entregar.

## Desenho do estudo

Estudo exploratório *in silico*, de integração de bases de dados públicas, para
identificar pares planta medicinal × fármaco com risco potencial de interação
farmacocinética no âmbito do SUS. O percurso parte das plantas, passa pelos seus
compostos e pelas enzimas de metabolismo, e chega aos fármacos: planta →
compostos → enzimas → fármacos. A cada par identificado acrescentou-se, quando
disponível, a informação farmacogenética correspondente.

Não houve coleta de dados primários nem envolvimento de seres humanos, de modo
que o estudo dispensa apreciação por comitê de ética.

## Plantas estudadas

Foram estudadas 12 plantas da RENISUS, identificadas pelo nome popular e pela
espécie adotada neste trabalho:

| Nome popular | Espécie |
|---|---|
| Alho | *Allium sativum* L. |
| Babosa | *Aloe vera* (L.) Burm. f. |
| Boldo-brasileiro | *Plectranthus barbatus* Andrews |
| Camomila | *Matricaria chamomilla* L. |
| Cúrcuma | *Curcuma longa* L. |
| Garra-do-diabo | *Harpagophytum procumbens* DC. |
| Gengibre | *Zingiber officinale* Roscoe |
| Guaraná | *Paullinia cupana* Kunth |
| Hortelã-pimenta | *Mentha* × *piperita* L. |
| Maracujá | *Passiflora alata* Curtis |
| Pata-de-vaca | *Bauhinia forficata* Link |
| Unha-de-gato | *Uncaria tomentosa* (Willd. ex Roem. & Schult.) DC. |

Duas escolhas de espécie merecem registro. Para o maracujá adotou-se
*P. alata*, espécie nativa e a que consta da Farmacopeia Brasileira como
maracujá-doce, e não *P. incarnata*, mais frequente na literatura internacional.
Para o boldo adotou-se *P. barbatus*, o boldo-brasileiro da RENISUS, que não
possui monografia na Farmacopeia Brasileira; a monografia denominada "Boldo"
(PM021-01) refere-se a *Peumus boldus*, espécie distinta.

## Marcadores químicos

Para cada planta foi montada uma lista dos seus marcadores químicos e
constituintes principais. Cada marcador foi conferido nas monografias da
Farmacopeia Brasileira, 8ª edição, volume II (Plantas Medicinais), tomando como
marcador oficial a substância declarada na seção Definição, no formato "contendo,
no mínimo, X% de ...", e confirmada na seção Doseamento.

Os marcadores foram classificados em duas categorias:

- **de monografia**, quando declarados como marcador na Farmacopeia Brasileira;
- **da literatura**, quando descritos como constituintes da espécie na
  literatura científica, sem figurar como marcador na monografia, ou quando a
  espécie não possui monografia brasileira.

A classificação de cada um dos 53 marcadores, com a referência correspondente,
está em `dados/manuais/validacao_marcadores.csv`. Entre eles, 19 são de
monografia, 33 da literatura e 1 foi descartado. Essa distinção é retomada
adiante, na análise de sensibilidade.

## Obtenção dos compostos

Os compostos de cada espécie foram obtidos do **COCONUT** (*COlleCtion of Open
NatUral producTs*), versão 11/2026, por busca do binômio da espécie no campo
`organisms`. Foram recuperados 2207 pares planta × composto.

Compostos idênticos foram agrupados pelo primeiro bloco do InChIKey, que
corresponde ao esqueleto da molécula, de modo que a mesma substância registrada
com estereoquímica diferente não fosse contada duas vezes.

Um composto foi classificado como **ativo principal** quando correspondeu a um
marcador da sua própria planta, pelo nome em inglês ou pelo número CAS. O
critério é por planta, e não por molécula: uma substância pode ser marcador de
uma espécie e constituinte secundário de outra. Foram identificados 56 ativos
principais.

## Atividade sobre enzimas de metabolismo

A atividade dos compostos sobre as enzimas de interesse foi obtida do **ChEMBL**,
pela API REST, para os seguintes alvos humanos:

| Alvo | ChEMBL ID |
|---|---|
| CYP3A4 | CHEMBL340 |
| CYP2D6 | CHEMBL289 |
| CYP2C9 | CHEMBL3397 |
| CYP1A2 | CHEMBL3356 |
| CYP2C19 | CHEMBL3622 |
| P-glicoproteína (ABCB1) | CHEMBL4302 |

A busca foi feita pelo esqueleto do InChIKey, e não pelo InChIKey completo,
porque as duas bases registram a estereoquímica de forma diferente para a mesma
substância. Cada correspondência foi marcada como **exata**, quando o InChIKey
coincide por inteiro, ou **por esqueleto**, quando o dado provém de outro
estereoisômero. Quando havia dado do próprio composto, os registros de outros
estereoisômeros foram descartados.

### Padronização das atividades

Cada registro recebeu três atributos:

- **efeito**: inibição, indução, ativação, substrato, ligação ou outro,
  determinado pelo tipo de medida e pela descrição do ensaio;
- **resultado**: ativo, inativo, inconclusivo ou indeterminado;
- **força**: forte, moderada ou fraca.

Como medida comum adotou-se o **pX**, isto é, o `pchembl_value` do ChEMBL ou, na
sua ausência, o valor −log₁₀ da concentração molar calculado a partir do valor
informado. Considerou-se **ativo** o registro com comentário "Active" no ChEMBL
ou com valor de até 10 µM, mesmo ponto de corte adotado nos painéis de triagem do
PubChem; **inativo** o registro com comentário "Not Active" ou valor acima desse
limite. Registros sem valor e sem comentário foram classificados como
indeterminados e não foram usados como evidência. Os cinco registros assinalados
pelo ChEMBL como suspeitos foram descartados.

A força foi derivada do pX: forte até 1 µM (pX ≥ 6), moderada entre 1 e 10 µM
(pX entre 5 e 6) e fraca acima disso. Estudos de indução, que medem ativação do
receptor PXR ou expressão enzimática em vez de concentração inibitória, foram
considerados relevantes mesmo sem força medida.

Foram padronizados 2998 registros de atividade.

### Dados da literatura

Compostos sem dado no ChEMBL foram complementados por busca na literatura. Cada
registro foi conferido no artigo original antes de ser incorporado, e entrou na
análise com `fonte = "literatura"`, submetido às mesmas regras de padronização. Foram incorporados 10 registros, referentes a
kaempferitrina, vitexina, isovitexina, mentol, forskolina, alcaloides oxindólicos
e harpagídeo.

## Fármacos da RENAME

Os 618 princípios ativos da RENAME foram cruzados com a tabela *Drug Development
and Drug Interactions: Table of Substrates, Inhibitors and Inducers*, do FDA, que
classifica fármacos como substratos, inibidores ou indutores de CYP3A4, CYP2C9,
CYP2D6 e P-glicoproteína, com o respectivo grau de sensibilidade.

O cruzamento usou dois caminhos: correspondência através dos identificadores do
ClinPGx e busca direta entre os nomes em português e em inglês, com normalização
fonética e remoção de sais e complementos. As correspondências não exatas foram
revisadas manualmente e estão registradas em
`dados/manuais/validacao_FDA_RENAME.csv`. Dos 618 princípios ativos, 25 foram
identificados como substratos das enzimas de interesse.

## Cruzamento planta × fármaco

Um par planta × fármaco foi estabelecido quando um composto da planta inibe ou
induz uma enzima da qual o fármaco é substrato. O mecanismo foi registrado em
cada par: a inibição implica aumento da exposição ao fármaco, e a indução,
redução.

A força da evidência de cada par foi classificada em três níveis:

- **alta**: ativo principal da planta, com efeito forte ou moderado medido no
  próprio composto, e fármaco classificado como substrato sensível pelo FDA;
- **média**: ativo principal com efeito forte ou moderado, ou qualquer composto
  com efeito forte medido nele próprio;
- **baixa**: os demais casos, incluindo efeito fraco, composto secundário ou dado
  proveniente de outro estereoisômero.

Os níveis alto e médio exigiram ainda que o número de registros ativos fosse pelo
menos igual ao de registros inativos, de modo que evidência contraditória
permanecesse no nível baixo. Substratos de P-glicoproteína, para os quais o FDA
não atribui grau de sensibilidade, foram limitados ao nível médio.

Foram identificados 232 pares planta × fármaco, dos quais 123 envolvem ativos
principais e 78 foram classificados como de evidência alta.

## Camada farmacogenética

Para os pares que passam por CYP2C9 e CYP2D6, enzimas com polimorfismo clínico
estabelecido, acrescentou-se a informação do **ClinPGx** (antigo PharmGKB):
nível de evidência das anotações (1A a 4), alelos de função reduzida ou nula
segundo a classificação do CPIC, e existência de diretriz clínica.

O pressuposto é o da **fenoconversão**: em portadores de alelos de função
reduzida, a inibição da enzima por um composto da planta soma-se ao efeito
genético, de modo que o indivíduo passa a comportar-se como metabolizador mais
lento e a exposição ao fármaco aumenta além do previsto pelo genótipo isolado.
Foram identificados 8 pares nessa condição.

## Análise de sensibilidade

Como parte dos marcadores provém da literatura e não das monografias oficiais,
toda a análise foi repetida considerando apenas os marcadores de monografia:

| Recorte | Plantas | Fármacos | Pares | Evidência alta |
|---|---|---|---|---|
| Monografia e literatura | 7 | 21 | 123 | 78 |
| Apenas monografia | 3 | 21 | 55 | 26 |

A análise principal adota o recorte mais amplo, por duas razões: o marcador
oficial é escolhido por conveniência analítica para controle de qualidade, e não
por relevância farmacológica; e três das plantas excluídas pelo recorte restrito
não possuem monografia brasileira, de modo que a exclusão refletiria a cobertura
regulatória e não a evidência disponível.

## Banco de dados e reprodutibilidade

Os resultados foram consolidados num banco SQLite com as tabelas `plantas`,
`compostos`, `atividades`, `farmacos_enzimas`, `interacoes` e
`farmacos_genetica`, além de duas *views* que reúnem os pares com a origem dos
dados e a camada genética.

Toda a análise foi conduzida em Python 3.12 com pandas 2.2 e SQLite 3.45. Os
scripts, as tabelas intermediárias e o banco estão disponíveis em
<https://github.com/anxmarks/fitointer-sus>, organizados em sete etapas
executáveis em sequência. Os arquivos de origem que não podem ser redistribuídos,
por tamanho ou por licença, estão descritos no README com as instruções de
obtenção.

## Limitações

Três limitações condicionam a leitura dos resultados.

A **cobertura dos dados de atividade** é parcial: dos 56 ativos principais,
apenas 19 possuem atividade medida sobre as enzimas estudadas. As plantas com
mais pares identificados são, portanto, aquelas cujos marcadores foram mais
estudados, e não necessariamente aquelas de maior risco.

A **origem da evidência** é heterogênea. Parte expressiva dos registros ativos
provém de triagens automatizadas de alto rendimento do PubChem, menos confiáveis
que ensaios conduzidos para medir aquela enzima especificamente. A proporção
entre as duas origens está reportada nos resultados.

A **transposição para a clínica** não é direta. Os dados são de ensaios *in
vitro*, com concentrações que não correspondem necessariamente às alcançadas após
uso oral do fitoterápico, e não consideram teor do preparado, posologia nem
biodisponibilidade. Os pares identificados indicam hipóteses de interação a serem
investigadas, e não interações estabelecidas.
