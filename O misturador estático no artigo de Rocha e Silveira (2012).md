# O misturador estático no artigo de Rocha e Silveira (2012)

*Relatório de apoio: explicação da Seção 4 do artigo "Estudo e aplicação de simulação computacional em problemas simples de mecânica dos fluidos e transferência de calor" (Rev. Bras. Ens. Fís. 34(3), 4306, 2012).*

## 1. Onde esse caso se encaixa no artigo

O artigo de Paulo Alexandre Costa Rocha e João Victor Pinto da Silveira (UFC) quer mostrar o desempenho da simulação computacional em problemas clássicos de mecânica dos fluidos e transferência de calor. Eles usam o software comercial Ansys-CFX 12.1, que se baseia no método dos volumes finitos, e comparam os resultados com experimentos ou com dados da literatura.

São quatro casos:

1. Escoamento de ar sobre um perfil aerodinâmico (NACA 4412).
2. **Misturador estático** (o caso que estamos reproduzindo).
3. Escoamento sobre uma placa plana normal ao fluxo de ar.
4. Viscosímetro rotacional.

Na conclusão, os autores consideram que a maioria das simulações ficou próxima dos experimentos e que erros de até cerca de 30% são esperados nesse tipo de ferramenta. O misturador é o caso com o menor erro do artigo: 5%.

## 2. O que foi feito no experimento

A ideia é simples: misturar água quente e água fria, com temperaturas conhecidas, e medir a temperatura da mistura na saída.

- O misturador é um tubo em "T" (Figs. 8 e 9). Há uma entrada em cada extremidade do trecho horizontal e uma única saída pela perna vertical. As cotas estão na Fig. 8, em milímetros.
- Foram usados **7 L de água a 80 °C** e **7 L de água a 5 °C**, despejados ao mesmo tempo, um de cada lado.
- O interior do misturador começou cheio de água à temperatura ambiente. Os autores esperaram essa água sair e só então mediram a temperatura da mistura.
- **Resultado experimental: 40 °C.**

## 3. De onde saem as vazões (equação de Bernoulli)

Para simular, o CFX precisa saber quanta água entra por cada lado. O artigo calcula isso com a equação de Bernoulli, considerando que a velocidade inicial é nula e que as entradas e a saída estão abertas para a atmosfera:

> p₁ + ρV₁²/2 + ρgh₁ = p₂ + ρV₂²/2 + ρgh₂

A pressão é a mesma (atmosférica) nos dois pontos e a velocidade inicial é zero. Sobra só a conversão da altura em velocidade:

> V₂ = √(2gΔh) ≈ 2,426 m/s

Com essa velocidade, a vazão volumétrica total é Q = A·V₂ ≈ 0,000149388 m³/s, em que A = πD²/4 é a área do tubo.

### Dois dados que o artigo não escreve, mas que dá para recuperar

O texto não informa o diâmetro nem o desnível. Eles podem ser deduzidos a partir dos números publicados:

| Grandeza | Como se obtém | Valor |
| --- | --- | --- |
| Desnível Δh | Δh = V₂² / (2g) | ≈ 0,30 m |
| Área do tubo | A = Q / V₂ | ≈ 6,16 × 10⁻⁵ m² |
| Diâmetro D | D = √(4A/π) | ≈ 8,855 mm |

O valor de 0,30 m é compatível com a cota vertical da Fig. 8, mas vale conferir isso no PDF.

### Vazões mássicas por entrada

Os autores consideram que a vazão calculada Q é o **dobro** da vazão que entra por cada lado. Ou seja, cada entrada recebe Q/2. Como se conhece o volume específico (v = 1/ρ) da água em cada temperatura, a vazão mássica de cada entrada é:

> ṁ = Q / (2·v)

| Entrada | Volume específico (m³/kg) | Vazão mássica |
| --- | --- | --- |
| 80 °C | 1,0291 × 10⁻³ | 0,0725 kg/s |
| 5 °C | 1,0001 × 10⁻³ | 0,0747 kg/s |

As duas entradas têm a **mesma vazão volumétrica** (Q/2, cerca de 74,7 mL/s). A água quente é menos densa, então a vazão mássica dela é um pouco menor. Esse detalhe é importante para o resultado, como será visto adiante.

## 4. A simulação feita no CFX

- Foi simulada **somente a região central do "T"** (Figs. 10 e 11), por ser a de maior interesse. Os braços longos do experimento não entram.
- A malha é composta por elementos tetraédricos (Fig. 11).
- As condições de contorno são as vazões mássicas acima, nas duas entradas opostas, a 80 °C e a 5 °C, e a saída pela perna vertical.
- O artigo mostra o campo de temperatura em um plano (Fig. 12) e as linhas de corrente coloridas pela temperatura (Fig. 13). As escalas de cor estão em kelvin, de cerca de 278 K a 353 K.
- A temperatura de saída foi obtida por uma **média ponderada** da temperatura na seção de saída. O resultado foi **42 °C**.

O texto desse caso não detalha o modelo de turbulência nem faz estudo de malha. Os detalhes do k-ε aparecem nas descrições dos outros casos.

## 5. O erro de 5%

O erro relativo é a diferença entre experimento e simulação, dividida pelo valor experimental:

> erro = |T\_exp − T\_sim| / T\_exp × 100 = |40 − 42| / 40 × 100 = **5%**

Os autores concluem que isso demonstra a eficiência da simulação numérica para esse caso.

## 6. Leitura crítica: o que o resultado realmente diz

### 6.1 A temperatura de saída já está "determinada" pela conservação de energia

Se as paredes não trocam calor (como se supõe na simulação), toda a energia que entra sai. A temperatura da mistura, com calor específico praticamente constante, é a média das temperaturas ponderada pelas vazões **mássicas**:

> T = (0,0725 × 80 + 0,0747 × 5) / (0,0725 + 0,0747) ≈ 41,9 °C

Ou seja, ≈ 42 °C. Repare que a média aritmética simples (42,5 °C) seria um pouco maior, e a ponderada fica menor porque entra um pouco mais de massa de água fria.

Então o 42 °C do CFX é, essencialmente, a conservação de energia funcionando. Qualquer simulação correta, com qualquer método ou linguagem, vai dar valor muito próximo de 42 °C com essas vazões. O que o CFX acrescenta é **como** a temperatura se distribui dentro do tubo, e não o valor médio na saída.

### 6.2 Por que o experimento deu 40 °C

A diferença de cerca de 2 °C vem do experimento, que não é uma situação ideal:

- Há **perda de calor** para o ambiente ao longo de todo o tubo, que é maior do que a região simulada. Perder 2 K nessa vazão exige cerca de 1,2 kW (0,147 kg/s × 4190 J/kg·K × 2 K), então uma parede pequena não explica sozinha.
- O regime não é perfeitamente permanente. Com 7 L por lado e 74,7 mL/s por entrada, o experimento dura cerca de **94 segundos**, e parte desse tempo é gasto expulsando a água inicial à temperatura ambiente.
- A medição manual da temperatura tem incerteza.

### 6.3 Pontos de atenção do artigo

- O resultado de 5% depende de **um único experimento**, uma única medida de 40 °C.
- Não há estudo de malha nem de sensibilidade neste caso (os próprios autores comentam essa limitação no caso do perfil aerodinâmico).
- Diâmetro e desnível não são explicitados no texto.

## 7. Glossário rápido

- **Equação de Bernoulli:** relação entre pressão, velocidade e altura em um escoamento ideal; aqui serve para converter um desnível em velocidade.
- **Vazão volumétrica (Q):** volume de fluido por segundo (m³/s).
- **Vazão mássica (ṁ):** massa de fluido por segundo (kg/s).
- **Volume específico (v):** inverso da massa específica, v = 1/ρ.
- **Média ponderada:** média em que cada região da saída conta de acordo com a quantidade de fluido que passa por ela.
- **Método dos volumes finitos:** divide o domínio em pequenos volumes e impõe a conservação de massa, quantidade de movimento e energia em cada um.
- **Erro relativo:** diferença entre experimento e simulação em proporção ao valor experimental.
