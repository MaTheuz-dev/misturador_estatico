# Como funciona a nossa simulação do misturador estático (Python e volumes finitos)

*Relatório de apoio: o que o código faz, o que acontece fisicamente dentro do "T" e como ler a tela do programa.*

## 1. Objetivo

Refazer o caso do misturador estático do artigo de Rocha e Silveira (2012), que foi resolvido no Ansys-CFX, usando **Python** e o **método dos volumes finitos** escrito por nós. A pergunta do trabalho é se esse caminho chega a um erro menor do que os 5% do artigo.

O código está dividido em dois arquivos:

- `misturador_fd.py`: o núcleo numérico (resolve o escoamento e a temperatura).
- `interface_simples.py`: a tela, que recebe os dados, chama o solver e desenha os resultados.

## 2. O que foi mantido do artigo

| Item | No artigo | Na nossa simulação |
| --- | --- | --- |
| Vazões de entrada | Bernoulli: V₂ = √(2gΔh) = 2,426 m/s | Igual (Δh = 0,30 m) |
| Vazão por entrada | Q/2, convertida em massa pelo volume específico | Igual: ṁ quente ≈ 0,0726 kg/s e ṁ fria ≈ 0,0747 kg/s |
| Temperaturas | 80 °C e 5 °C | Igual |
| Região simulada | Só o "T" central | Igual |
| Paredes | Sem troca de calor | Igual (adiabáticas) |
| Temperatura de saída | Média ponderada na saída | Igual (ponderada pelo fluxo) |
| Erro |  | T\_exp − T\_sim |

## 3. O que é diferente do artigo

- O CFX resolve o problema em **3D**. A nossa simulação é **2D**, no plano do "T".
- O CFX usa o modelo de turbulência **k-ε**. Nós usamos uma **viscosidade turbulenta constante**, que é uma simplificação (explicada na Seção 5).
- A malha é estruturada, de células quadradas, e não de tetraedros.

## 4. A geometria e a malha

O domínio é um "T" de diâmetro D = 8,855 mm:

- cada braço horizontal tem **4 diâmetros** de comprimento (≈ 35 mm);
- a perna vertical tem **6 diâmetros** (≈ 53 mm);
- o tubo tem 1 diâmetro de largura (≈ 8,9 mm).

O tamanho total no gráfico é de cerca de 80 mm de largura por 62 mm de altura. A malha usa **8 células por diâmetro**, o que dá células de ≈ 1,1 mm e um total de **960 células de fluido**.

As condições de contorno são:

- **Entrada esquerda:** velocidade uniforme para a direita, T = 80 °C.
- **Entrada direita:** velocidade uniforme para a esquerda, T = 5 °C.
- **Paredes:** não há escorregamento (velocidade zero) e não há troca de calor.
- **Saída (parte de baixo da perna):** pressão de referência igual a zero.

## 5. Passo a passo do que o código calcula

### 5.1 Vazões e velocidades (igual ao artigo)

O código calcula V₂ = √(2gΔh) e Q = A·V₂. Divide por dois para cada entrada e converte em massa com a densidade da água em cada temperatura. Depois converte as vazões em velocidades de entrada:

- cada entrada com cerca de **1,2 m/s**;
- na saída, as duas vazões se somam e a velocidade fica em torno de **2,4 m/s**, praticamente o V₂ de Bernoulli;
- o número de Reynolds na saída é cerca de **33.800**, ou seja, o escoamento real é turbulento.

### 5.2 O escoamento: o que é resolvido

O escoamento é incompressível e obedece a duas leis:

1. **Conservação de massa:** o que entra em cada célula sai (divergente da velocidade igual a zero).
2. **Quantidade de movimento:** transporte da velocidade pelo próprio escoamento (advção), espalhamento por viscosidade (difusão) e forças de pressão.

**A turbulência:** o escoamento real tem vórtices pequenos que misturam o fluido muito mais do que a viscosidade da água faria. Em vez de resolver isso com k-ε, o código soma à viscosidade da água uma **viscosidade turbulenta** constante:

> ν\_t = ct × U × D, com ct = 0,01

Isso dá ν\_t ≈ 2 × 10⁻⁴ m²/s, cerca de **300 vezes** a viscosidade molecular. O Reynolds efetivo cai de \~33.800 para **100**. É um valor ajustável e escolhido por nós, e não um resultado calculado, e é a maior diferença de modelagem em relação ao artigo.

### 5.3 O método numérico

- **Volumes finitos:** cada célula é um pequeno volume em que se faz o balanço do que entra e do que sai pelas quatro faces.
- **Malha deslocada:** as velocidades ficam nas faces das células e a pressão no centro. Isso evita oscilações não físicas na pressão.
- **Advção upwind de 1ª ordem:** o valor transportado vem sempre da célula "de onde o fluido está vindo". É estável, porém um pouco difusiva.
- **Acoplamento pressão-velocidade por projeção (passo fracionado):** em cada passo de tempo, (1) calcula-se uma velocidade provisória sem pressão, (2) resolve-se uma equação de Poisson para a pressão que torna o divergente nulo, (3) corrige-se a velocidade com o gradiente dessa pressão. A matriz da equação de Poisson não muda, então ela é fatorada uma só vez (decomposição LU).
- **Regime permanente por avanço pseudo-temporal:** o código "avança no tempo" até a velocidade parar de mudar. No caso padrão isso leva cerca de **600 passos**.

### 5.4 A temperatura

Com o escoamento já convergido, a temperatura é resolvida **uma única vez**, como um sistema linear. Em cada célula, a energia que entra transportada pelo escoamento (com upwind) e espalhada por difusão térmica deve ser igual à que sai. A difusão térmica efetiva soma a da água com a turbulenta:

> α\_ef = α + ν\_t / Pr\_t, com Pr\_t = 0,9

Para as paredes, o código permite incluir uma perda de calor (parâmetro h), mas no caso do artigo ela fica desligada (zero).

### 5.5 Pós-processamento

- **T de saída:** média da temperatura das células da saída, ponderada pelo fluxo de fluido de cada célula.
- **Desvio padrão (σ):** quanto a temperatura varia ao longo da saída.
- **Índice de mistura:** MI = 1 − σ/σ₀. Vale 1 se a mistura é perfeita e 0 se as correntes saem totalmente separadas.
- **Erro relativo:** definido como no artigo, em °C.

## 6. O que está acontecendo no "T"

Este é o resultado do caso padrão (que aparece na tela):

| Grandeza | Valor |
| --- | --- |
| ṁ quente / ṁ fria | 0,0726 / 0,0747 kg/s |
| Re saída / Re efetivo | \~33.800 / 100 |
| T de saída (média ponderada) | 41,97 °C |
| T pelo balanço de energia | 41,97 °C |
| Desvio padrão na saída σ | \~13 K |
| Índice de mistura | \~0,65 |
| Erro (°C, como o artigo) | 4,91% |

**A história física, passo a passo:**

1. A água quente entra pela esquerda e a fria pela direita, com velocidades parecidas e em sentidos opostos.
2. As duas correntes se encontram no centro do tubo horizontal, bem em cima da perna vertical. Como não têm para onde ir na horizontal, elas **se chocam e viram para baixo**, saindo pela perna.
3. As linhas de corrente do gráfico mostram isso: elas vão retas pelos braços e fazem a curva na junção.
4. Na perna vertical, a água quente fica do lado **esquerdo** e a fria do lado **direito**. Entre elas existe uma faixa de transição, onde a temperatura vai de \~80 a \~5 °C. É por isso que o campo de temperatura mostra vermelho à esquerda, azul à direita e um degradê no meio.
5. Ao longo da perna, a difusão (molecular e turbulenta) vai alargando essa faixa e misturando as duas correntes, mas, em apenas 6 diâmetros, ela não chega a uniformizar tudo.

**Por isso o perfil na saída não é uniforme.** A temperatura vai de cerca de 61 °C de um lado a cerca de 22 °C do outro, e o índice de mistura é só \~0,65. O misturador "mistura parcialmente". Mesmo assim, a média ponderada dá 41,97 °C.

## 7. Como interpretar o resultado

### 7.1 O número de 41,97 °C é uma verificação, e não uma descoberta

A T de saída da simulação é **igual** à do balanço de energia (41,97 °C). Isso mostra que o código conserva energia, o que é um bom teste de que está correto. Mas também mostra que, com paredes adiabáticas e essas vazões, a temperatura média de saída não depende da malha nem do modelo de turbulência. Ela é fixada pela conservação de energia. Malha, turbulência e geometria só mudam **como** a temperatura se distribui (σ e índice de mistura).

### 7.2 Sobre o erro de 4,91% contra 5,00%

O CFX deu 42 °C e nós demos 41,97 °C. A diferença de 0,09 ponto percentual é só arredondamento e não representa uma melhora real. Os 2 °C de diferença até o experimento (40 °C) vêm do próprio experimento: perda de calor no tubo todo, água inicial à temperatura ambiente, regime não permanente (\~94 s de teste) e medição manual. Nenhuma das duas simulações tem esses efeitos.

### 7.3 Sobre o erro em kelvin

O código também calcula o erro usando a temperatura em K no denominador (0,63%). Isso é fisicamente mais defensável, porque 0 °C é uma escolha arbitrária de escala, mas **não é a definição do artigo**. Se for usar, é preciso dizer claramente que a definição mudou. Por isso a tela mostra apenas o erro em °C.

## 8. Limitações a declarar na apresentação

- O modelo é 2D, e o escoamento real é 3D.
- A turbulência é simplificada, com ν\_t constante (ct = 0,01) no lugar do k-ε.
- A malha é grossa (8 células por diâmetro) e a advção é de 1ª ordem.
- A critério de convergência é relativamente frouxo (tolerância de 3%).
- Paredes sem troca de calor e regime permanente, o que não ocorre no experimento.
- Só a região central do "T" é simulada, como no artigo.

## 9. Como ler a tela do programa

- **Campos "Condições":** Δh, D, T quente, T fria e T experimental. O botão *Padrão do artigo* restaura os valores do artigo e já simula.
- **Gráfico de cima:** campo de temperatura (cores) e linhas de corrente (traços pretos). As caixas coloridas mostram a temperatura das duas entradas e a **temperatura prevista na saída**, com uma seta. A marca preta na barra de cores indica onde essa temperatura cai na escala.
- **Gráfico de baixo:** barras comparando experimento, CFX (artigo) e esta simulação, cada uma com o erro correspondente. A barra do CFX só aparece quando as condições são as do artigo.
- **Texto à esquerda:** vazões, T de saída, T pelo balanço de energia e erros.
- **Aviso vermelho:** aparece quando se muda um campo depois de simular. Significa que o gráfico e os números ainda são da simulação anterior; é preciso clicar em *Simular* (ou apertar Enter).
- **Mudando as temperaturas:** o erro só faz sentido se a T experimental for a medida nas mesmas condições. Se não houver experimento, deixe o campo vazio e compare com o balanço de energia.

## 10. Possíveis próximos passos

- Estudo de malha para ver como σ e o índice de mistura mudam com o refinamento.
- Estudo de sensibilidade à viscosidade turbulenta (ct), já que ela é a hipótese mais forte do modelo.
- Incluir perda de calor na geometria completa do experimento, para ver se isso explica os 40 °C medidos.
- Versão 3D com um modelo de turbulência mais próximo do k-ε.
