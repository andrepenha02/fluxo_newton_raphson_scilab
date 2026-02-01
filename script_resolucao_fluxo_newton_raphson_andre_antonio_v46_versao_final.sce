//*******************************
//IFMA - Curso de Engenharia Elétrica 
//Disciplina: Sistemas Elétricos
//Professor: HELTON DO NASCIMENTO ALVES
//
//André Penha Soares Silva 
//Matricula: 20212EE0013
//
//Antônio Dias Neto 
//Matricula: 20191EE0012
//
//Script para resolução de fluxo de potencia
//de um Sistema Elétrico de Potência
//pelo metodo de newton raphson
// v46.0 17/01/2026
//*******************************

clear();
clc();
close();


global Zb ; //definindo Zb como glogal para ser editável via funcoes
Zb = []; //inicializando Zb vazia

global barras_existentes; //definindo barras_existentes como glogal para ser editável via funcoes
barras_existentes = []; //inicializando barras_existentes como vazia

//compilado dos dados vindos da leitura do arquivo 'dados_barras.txt'
global dados_numericos_ramos;
dados_numericos_ramos = [];

//compilado dos dados vindos da leitura do arquivo 'tipoBar_barras.txt'
global dados_numericos_barras;
dados_numericos_barras = [];


global mapeamento; //matriz que mapeia a barra fisica com sua posicao na matriz Zb
mapeamento = []; //inicializando mapeamento como vazia
//estrutura do mapemaento
//   Barra fisica | Posicao em Zb

//chute inicial de tensao.
//vai ser o valor de V da barra slack
global chute_inicial_tensao
chute_inicial_tensao = []

//chute inicial de angulo
//vai ser o valor de theta da barra slack
global chute_inicial_angulo
chute_inicial_angulo = []

global tb_jacobiano_numerico
tb_jacobiano_numerico = []

//vetor de funcoes
global F
F = [];


//tabela da incognitas que sao desconhecidas antes do fluxo
global tb_incognitas_valores;
tb_incognitas_valores = [];

//variavel auxiliar
global X_antigo;
X_antigo = [];

//variavel auxiliar
global X_novo;
X_novo = [];

//para os calculos de Pk e Qk apos rodar o fluxo
global tb_potencias;
tb_potencias = [];

printf('\n*************************************************************');
printf('\n Resolucao de Fluxo de Potencia pelo Metodo de Newton Raphson');
printf('\n*************************************************************');


//dados_barras.txt no formato:
// De:  Para:   Resistencia R(ohms)    Reatencia indutiva Xj(ohms):
//abre o arquivo dados_barras.txt no identificador fd
fd = mopen("dados_barras.txt", "r");

//grava no vetor dados_brutos_string as linhas lidos do arquivo texto
dados_brutos_string = mgetl(fd);
// fecha o identificador fd
mclose(fd);

//armazena em num_linhas o numero de linhas do vetor dados_brutos
//incluindo as linhas em branco
num_linhas = size(dados_brutos_string)(1,1);

//remove linhas vazias
//importante para evitar erros
j=1; //indice para a matriz dados_filtrados
for i = 1:num_linhas
    //testa se a linha está vazia
    if dados_brutos_string(i,1)<>""
       dados_filtrados_string(j, :) = dados_brutos_string(i,:);        
       j= j+1;
    end
end

//atualizando num_linhas
num_linhas = size(dados_filtrados_string)(1,1);

//matriz complexa dados_numericos_ramos com o formato:
// De:  Para:   Impedancia linha(R+Xj):
dados_numericos_ramos = zeros(num_linhas,3);

for i = 1:num_linhas
    quebras = tokens(dados_filtrados_string(i));

    //inserindo na matriz dados_numericos_ramos as barras De:
    s1 = quebras(1);
    s1 = strsubst(s1, " ", "");
    dados_numericos_ramos(i,1) = evstr(s1);

    //inserindo na matriz dados_numericos_ramos as barras Para:
    s2 = quebras(2);
    s2 = strsubst(s2, " ", "");
    dados_numericos_ramos(i,2) = evstr(s2);    

    //inserindo na matriz dados_numericos_ramos a impedancia das linhas:
    s3 = quebras(3);
    s3 = strsubst(s3, " ", "");
    s4 = quebras(4);
    s4 = strsubst(s4, " ", "");
    s5 = s3 +'+%i*'+s4;
    dados_numericos_ramos(i,3) = evstr(s5);    
end

/*
printf('\n+------------------------+');
printf('\n|  Barra de Referência   |');
printf('\n+------------------------+');
printf('\n|%11d             |', barra_referencia(1,1));
printf('\n+------------------------+');
*/

printf('\n+---------------------+');
printf('\n|   dados_barras.txt  |');
printf('\n+----------+----------+------------------------+');
printf('\n|   De:    |  Para:   |  Impedância da Linha:  |');
printf('\n+----------+----------+------------------------+');

for i=1:num_linhas 
    if imag(dados_numericos_ramos(i,3))<0 then
        printf('\n|%3d       |%3d       |  %8.3f%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    else
        printf('\n|%3d       |%3d       |  %8.3f+%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    end

end
printf('\n+----------+----------+------------------------+');
printf('\n');

//ordenacao de primeiro nivel na coluna De:
aux01 = 0; //variavel auxiliar 
for j=1:1:(size(dados_numericos_ramos)(1)-1)
    for i=1:1:(size(dados_numericos_ramos)(1)-1)
        if dados_numericos_ramos(i,1)>dados_numericos_ramos(i+1,1)
            aux01 = dados_numericos_ramos(i,:);
            dados_numericos_ramos(i,:) = dados_numericos_ramos(i+1,:);
            dados_numericos_ramos(i+1,:) = aux01;
        end    
    end
end

/*
//exibicao da ordenacao do 1o nivel de dados barra.txt
printf('\n+-------------------------------+');
printf('\n|   dados barra.txt  Ordenado N1|');
printf('\n+----------+----------+------------------------+');
printf('\n|   De:    |  Para:   |  Impedância da Linha:  |');
printf('\n+----------+----------+------------------------+');
for i=1:num_linhas 
    printf('\n|%3d       |%3d       |  %8.3f+%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
end
printf('\n+----------+----------+------------------------+');
printf('\n');
*/

//ordenacao de segundo nivel na coluna Para:
//identificando as faixas com o mesmo De:
inicio_faixa=1;
final_faixa=1;
for i=1:1:(size(dados_numericos_ramos)(1)-1)
    if dados_numericos_ramos(inicio_faixa,1)==dados_numericos_ramos(i+1,1)
        final_faixa =i+1;
        //ordenando somente entre inicio_faixa e final_faixa        
        aux01 = 0; //variavel auxiliar 
        for j=1:1:final_faixa-inicio_faixa
            for i=inicio_faixa:1:(final_faixa-1)
                if dados_numericos_ramos(i,2)>dados_numericos_ramos(i+1,2)
                    aux01 = dados_numericos_ramos(i,:);
                    dados_numericos_ramos(i,:) = dados_numericos_ramos(i+1,:);
                    dados_numericos_ramos(i+1,:) = aux01;
                end    
            end
        end
    end
    if dados_numericos_ramos(inicio_faixa,1)<>dados_numericos_ramos(i+1,1)
       inicio_faixa = i+1;
       final_faixa = i+1;
    end
end

//exibicao da ordenacao do 2o nivel de dados barra.txt
printf('\n+-----------------------------+');
printf('\n|  dados_barras.txt  Ordenado |');
printf('\n+----------+----------+-------+----------------+');
printf('\n|   De:    |  Para:   |  Impedância da Linha:  |');
printf('\n+----------+----------+------------------------+');

for i=1:num_linhas 
    if imag(dados_numericos_ramos(i,3))<0 then
        printf('\n|%3d       |%3d       |  %8.3f%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    else
        printf('\n|%3d       |%3d       |  %8.3f+%.3fj       |', dados_numericos_ramos(i,1), dados_numericos_ramos(i,2), real(dados_numericos_ramos(i,3)), imag(dados_numericos_ramos(i,3)));
    end        
end
printf('\n+----------+----------+------------------------+');
printf('\n');






//tipoBar_barras.txt no formato:
// indice_barra:    tipo_barra:    xxx:   yyy:
//onde:
//tipo de barra 0 (Vtheta-slack) valores xxx=V(modulo tensao) e yyy=theta(angulo da tensao) 
//tipo de barra 1 (PQ) valores xxx=Pk(potencia ativa) yyy:Qk(potencia reativa) 
//tipo de barra 2 (PV) valores xxx=Pk(potencia ativa) yyy:Vk
//
//abre o tipoBar_barras.txt no identificador fd_barras
fd_barras = mopen("tipoBar_barras.txt", "r");

//grava no vetor dados_brutos_string_barras as linhas lidos do arquivo texto
dados_brutos_string_barras = mgetl(fd_barras);
// fecha o identificador fd_barras
mclose(fd_barras);

//armazena em num_linhas_barras o numero de linhas do vetor dados_brutos_string_barras
//incluindo as linhas em branco
num_linhas_barras = size(dados_brutos_string_barras)(1,1);
dados_filtrados_string_barras = [];

//remove linhas vazias
//importante para evitar erros
j=1; //indice para a matriz dados_filtrados
for i = 1:num_linhas_barras
    //testa se a linha está vazia
    if dados_brutos_string_barras(i,1)<>""
       dados_filtrados_string_barras(j, :) = dados_brutos_string_barras(i,:);        
       j= j+1;
    end
end

//atualizando num_linhas
num_linhas_barras = size(dados_filtrados_string_barras)(1,1);

//matriz complexa dados_numericos_barras com o formato:
// indice_barra:  tipo_barra:  tensao(Vk):  angulo(theta):  Potencia_Ativa(Pk):  Potencia_reativa(Qk):)   
dados_numericos_barras = zeros(num_linhas_barras,6);

for i = 1:num_linhas_barras
    quebras = tokens(dados_filtrados_string_barras(i));

    //inserindo na matriz dados_numericos_barras o indice das barras
    s1 = quebras(1);
    s1 = strsubst(s1, " ", "");
    dados_numericos_barras(i,1) = strtod(s1);

    //inserindo na matriz dados_numericos_barras o tipo de barra:
    s2 = quebras(2);
    s2 = strsubst(s2, " ", "");
    dados_numericos_barras(i,2) = strtod(s2);    

    //inserindo na matriz dados_numericos_barras o xxx e yyy
    //que eh condicionado ao tipo de barra
    s3 = quebras(3);
    s3 = strsubst(s3, " ", "");
    s4 = quebras(4);
    s4 = strsubst(s4, " ", "");

    //para o caso de ser barra slack (Vtheta) o xxx eh Vk eh o yyy eh Theta
    if dados_numericos_barras(i,2)==0
        dados_numericos_barras(i,3) = strtod(s3);    
        dados_numericos_barras(i,4) = strtod(s4);            
        
        //carregando as variaveis dos chutes iniciais de tensao e angulo
        chute_inicial_tensao = dados_numericos_barras(i,3);
        chute_inicial_angulo = dados_numericos_barras(i,4);

        
    end
    //para o caso de ser barra PQ o xxx eh Pk eh o yyy eh Qk
    if dados_numericos_barras(i,2)==1
        dados_numericos_barras(i,5) = strtod(s3);    
        dados_numericos_barras(i,6) = strtod(s4);            
    end
    //para o caso de ser barra PV o xxx eh Pk eh o yyy eh Vk
    if dados_numericos_barras(i,2)==2
        dados_numericos_barras(i,5) = strtod(s3);    
        dados_numericos_barras(i,3) = strtod(s4);            
    end
end

//exibicao da tipo barras
printf('\n+-----------------------------+');
printf('\n|    tipoBar_barras.txt       |');
printf('\n+----------+------------+-------------+----------------+---------------------+-----------------------+');
printf('\n| Nº Barra | Tipo Barra | Tensao (Vk) | Angulo (theta) | Potencia Ativa (Pk) | Potencia Reativa (Qk) |');
printf('\n+----------+------------+-------------+----------------+---------------------+-----------------------+');

for i=1:num_linhas_barras 
    
    tipo_barra = [];
    tensao_barra = [];
    angulo_barra = [];
    pot_ativa_barra = [];
    pot_reativa_barra = [];
    
    //para o caso de ser barra slack (Vtheta) o xxx eh Vk eh o yyy eh Theta
    if dados_numericos_barras(i,2)==0 then
        tipo_barra = '     Vθ     ';
        tensao_barra = dados_numericos_barras(i,3);
        angulo_barra = dados_numericos_barras(i,4);
        pot_ativa_barra = '|         --          ';
        pot_reativa_barra = '|           --          |';
        printf('\n|%6.0f    |%s| %9.4f   | %9.4f      %s%s'    , dados_numericos_barras(i,1), tipo_barra, tensao_barra, angulo_barra, pot_ativa_barra, pot_reativa_barra);        
    end
    //para o caso de ser barra PQ o xxx eh Pk eh o yyy eh Qk
    if dados_numericos_barras(i,2)==1 then
        tipo_barra = '     PQ     ';   
        tensao_barra = '      --     |';
        angulo_barra = '       --       |';
        pot_ativa_barra = dados_numericos_barras(i,5);
        pot_reativa_barra = dados_numericos_barras(i,6);
        printf('\n|%6.0f    |%s|%s%s %13.4f       |%15.4f        |'    , dados_numericos_barras(i,1), tipo_barra, tensao_barra, angulo_barra, pot_ativa_barra, pot_reativa_barra);        
    end
    //para o caso de ser barra PV o xxx eh Pk eh o yyy eh Vk
    if dados_numericos_barras(i,2)==2 then
        tipo_barra = '     PV     ';    
        tensao_barra = dados_numericos_barras(i,3);
        angulo_barra = '       --       |';
        pot_ativa_barra = dados_numericos_barras(i,5);
        pot_reativa_barra = '|           --          |';
        printf('\n|%6.0f    |%s| %9.4f   |%s%14.4f       %s'    , dados_numericos_barras(i,1), tipo_barra, tensao_barra, angulo_barra, pot_ativa_barra, pot_reativa_barra);        
    end
end
printf('\n+----------+------------+-------------+----------------+---------------------+-----------------------+');
printf('\n');




//*********************************
//adaptacao dados_numericos_barras
//*********************************
//no arquivo 'tipoBar_barras.txt' os valores de P e Q sao trifasicos
//mas o fluxo eh monofosico, por isso, antes de entrar no fluxo
//eles sao dividos por 3
dados_numericos_barras (:,5)=dados_numericos_barras (:,5)/3
dados_numericos_barras (:,6)=dados_numericos_barras (:,6)/3
//trocado o sinal de P das barras PV.
//isso eh feito porque Pesp fica negativo para barras PQ e para barras PV eh positivo
//por isso para nao rastrear isso no fluxo eh feito logo aqui na entrada
for i=1:size(dados_numericos_barras)(1)
    if dados_numericos_barras(i,2)==2
       dados_numericos_barras(i,5)= dados_numericos_barras(i,5)*(-1);
    end
end







//**************************
//calculo da matriz Y barra
//**************************
//vai ser uma matriz quadrada
//determinando a barra de maior indice
maior_de = max(dados_numericos_ramos(:, 1));
maior_para = max(dados_numericos_ramos(:, 2));

//tamanho matriz KxK
if maior_de>=maior_para
    K = maior_de;
else
    K = maior_para;
end

//criando matriz com zeros nas dimensões KxK
Ybarra = zeros (K,K);
//calculo admitancias mutuas Yij
for i=1:K
    for j=1:K
        //printf('\nY - %d %d',i,j)        
        for m=1:size(dados_numericos_ramos)(1)            
            if dados_numericos_ramos(m,1)==i & dados_numericos_ramos(m,2)==j
                Ybarra(i,j)=Ybarra(i,j)+(1/(dados_numericos_ramos(m,3)))*(-1);
                //printf('\nfoi igual m=%d i=%d j=%d Y%d%d %.3f+(%.3fj)',m,i,j,i,j,real(Ybarra(i,j)),imag(Ybarra(i,j)))
                Ybarra(j,i)=Ybarra(j,i)+(1/(dados_numericos_ramos(m,3)))*(-1);
                //printf('\nfoi igual m=%d i=%d j=%d Y%d%d %.3f+(%.3fj)',m,j,i,j,i,real(Ybarra(j,i)),imag(Ybarra(j,i)))
            end
        end
    end
end


//calculo admitancais proprias Yii
for i=1:K
    for m=1:size(dados_numericos_ramos)(1)                
        if dados_numericos_ramos(m,1)==i | dados_numericos_ramos(m,2)==i
            Ybarra(i,i) = Ybarra(i,i)+ (1/(dados_numericos_ramos(m,3)));    
        end
    end
    //printf('\nY%d%d = (%.3f)+(%.3f)j',i,i,real(Ybarra(i,i)),imag(Ybarra(i,i)) )
end

/*
//vizualizacao elementos Yij
for i=1:K
    for j=1:K
        printf('\nY%d%d = (%.3f)+(%.3f)j',i,j,real(Ybarra(i,j)),imag(Ybarra(i,j)))                
    end
end
*/

printf('\n+----------------+');
printf('\n|   Ybarra       |');
printf('\n+-------------=--+');

for i=1:K
    printf('\n')
    for j=1:K        
        if imag(Ybarra(i,j))>=0 
            printf('%10.4f+%.4fj',real(Ybarra(i,j)),imag(Ybarra(i,j)))                
        else
            printf('%10.4f%.4fj',real(Ybarra(i,j)),imag(Ybarra(i,j)))                
        end
    end
end
printf('\n')


//gerando G (condutancia)
G = real(Ybarra);
//gerando B (susceptancia)
B = imag(Ybarra);



printf('\n+----------------------+');
printf('\n| G (Condutancia)      |');
printf('\n+-------------------=--+');

for i=1:K
    printf('\n')
    for j=1:K        
            printf('%12.4f   ',G(i,j))                
    end
end
printf('\n')

printf('\n+----------------------+');
printf('\n| B (susceptancia)     |');
printf('\n+-------------------=--+');

for i=1:K
    printf('\n')
    for j=1:K        
            printf('%10.4f   ',B(i,j))                
    end
end
printf('\n')








//*****************************************
//resolucao do problema de fluxo de carga
//*****************************************



//matriz tb_equacoes
// tem o formato:
// tipo_equacao    indice_barra
//
// onde tipo_equacao=1 é equacao de Pk
// tipo_equacao=2 é equacao de Qk
// indice_barra é a barra em si
//laco for para procura pela barras PQ e PV para gerar as equacoes P
//printf ('\ntb_equacoes');        
tb_equacoes = [];
for i=1:size(dados_numericos_barras)(1)
    if (dados_numericos_barras (i,2)==1 | dados_numericos_barras (i,2)==2) //==1 indica barras PQ e ==2 indica barra PV
        //printf('\n 1 - %d',  dados_numericos_barras (i,1));
        tb_equacoes($+1,1) = 1;
        tb_equacoes($,2) = dados_numericos_barras (i,1);
    end
end
//laco for para procura pela barras PQ para gerar as equacoes Q
for i=1:size(dados_numericos_barras)(1)
    if (dados_numericos_barras (i,2)==1) //==1 indica barras PQ 
        //printf('\n 2 - %d',  dados_numericos_barras (i,1));
        tb_equacoes($+1,1) = 2;
        tb_equacoes($,2) = dados_numericos_barras (i,1);        
    end
end
//disp(tb_equacoes)





//matriz tb_incognitas
// tem o formato:
// tipo_incognita    indice_barra
//
// onde tipo_incognita=1 é incognita 'theta' (angulo)
// tipo_incognita=2 é incognica 'V'
// indice_barra é a barra em si
//laco for para procura pela barras PQ e PV referentes a incognica 'theta'
//printf ('\n\ntb_incognitas');        
tb_incognitas = [];
for i=1:size(dados_numericos_barras)(1)
    if (dados_numericos_barras (i,2)==1 | dados_numericos_barras (i,2)==2) //==1 indica barras PQ e ==2 indica barra PV
        //printf('\n 1 - %d',  dados_numericos_barras (i,1));
        tb_incognitas($+1,1) = 1;
        tb_incognitas($,2) = dados_numericos_barras (i,1);
    end
end
//laco for para procura pela barras PQ referentes a incognita 'V'
for i=1:size(dados_numericos_barras)(1)
    if (dados_numericos_barras (i,2)==1) //==1 indica barras PQ 
        //printf('\n 2 - %d',  dados_numericos_barras (i,1));
        tb_incognitas($+1,1) = 2;
        tb_incognitas($,2) = dados_numericos_barras (i,1);        
    end
end
//disp(tb_incognitas)




//matriz tb_jacobiano_aux
// tem o formato:
// x_jacobiano   y_jacobiano   tipo_equacao   id_barra_equacao tipo_incognita ib_barra_incognita
//
// x_jacobiano eh a linha da matriz jacobiana
// y_jacobinao eh a coluna da matriz jacobina
// tipo_equacao se ==1 eh Pk se ==2 eh Qk
// id_barra_equacao eh o indice da barra referente a equacao
// tipo_incognita se ==1 é 'theta' se --2 eh 'V'
// id_barra_incognitca eh o indice da barra referente a incognita

//printf ('\n\ntb_jacobiano_aux');        
tb_jacobiano_aux = [];
i=[];
j=[];
N = size(tb_equacoes)(1);
//obs: para a dimensao da matriz jacobiano NxN o "N" é o numero de linhas da matriz tb_equacoes
for i=1:N
    for j=1:N
        tb_jacobiano_aux($+1,1) = i; //x_jacobiano
        tb_jacobiano_aux($,2) = j; //y_jacobinao
        tb_jacobiano_aux($,3) = tb_equacoes(i,1); //tipo_equacao
        tb_jacobiano_aux($,4) = tb_equacoes(i,2); //id_barra_equacao
        tb_jacobiano_aux($,5) = tb_incognitas(j,1); //tipo_incognita
        tb_jacobiano_aux($,6) = tb_incognitas(j,2); //ib_barra_incognita
    end
end
//disp(tb_jacobiano_aux);




//
//vizualizacao do formato da matriz jacobiana
//
printf('\nMatriz Jacobiana - Formato Geral\n')
valor_anterior = tb_jacobiano_aux(1,1); //auxiliar de troca de linha
numerador = []
denominador = []
item = []
a='∂ΔP'
b='∂ΔQ'
c='∂θ'
d='∂V'
for i=1:size(tb_jacobiano_aux)(1)
    if (valor_anterior<>tb_jacobiano_aux(i,1))
       printf ('\n');
       valor_anterior = tb_jacobiano_aux(i,1)
    end
        //montando o numerador
        if tb_jacobiano_aux(i,3) ==1
            numerador = a+string(tb_jacobiano_aux(i,4))
        end
        if tb_jacobiano_aux(i,3) ==2
            numerador = b+string(tb_jacobiano_aux(i,4))
        end
        //montando o denominador
        if tb_jacobiano_aux(i,5) ==1
           denominador = c+string(tb_jacobiano_aux(i,6))
        end
        if tb_jacobiano_aux(i,5) ==2
            denominador = d+string(tb_jacobiano_aux(i,6))
        end
        
        item = numerador+'/'+denominador;
        printf('%10s', item);
end




//tb_incognita_valores
// eh a mesma tb_incognita, porem com uma terceira coluna
// com os valores inicias para V e theta que sao fornecidas
//pela barra slack
//formato:
// tipo_incognita    indice_barra     valor
// onde tipo_incognita=1 é incognita 'theta' (angulo)
// tipo_incognita=2 é incognica 'V'
// indice_barra é a barra em si
//valor é a valor numerico de theta (tipo_incognita=1)ou tensao (tipo_incognita=2)
tb_incognitas_valores = tb_incognitas;
tb_incognitas_valores (:,3) = 0; //criando a 3a coluna com valores zerados
//correndo tb_incognita_valores e preenchendo com os valores inicias de tensao e angulo da barra slack
for i=1:size(tb_incognitas_valores)(1)
    if tb_incognitas_valores(i,1)==1
        tb_incognitas_valores(i,3) = chute_inicial_angulo;
        //printf('\n%d - %.4f - %.4f',tb_incognitas_valores(i,1),tb_incognitas_valores(i,2),tb_incognitas_valores(i,3));
    end
    if tb_incognitas_valores(i,1)==2
        tb_incognitas_valores(i,3) = chute_inicial_tensao;        
        //printf('\n%d - %.4f - %.4f',tb_incognitas_valores(i,1),tb_incognitas_valores(i,2),tb_incognitas_valores(i,3));
    end
end



//tb_variaveis_conhecidas
//
//tabela com a listagem das variaveis conhecidas. no caso V e theta da Vtheta e o V das barras PV
//tem o formato
// tipo_variavel    indice_barra    valor_variavel
//
//tipo_variavel: se =1 eh theta, se =2 eh V
//indice_barra: eh o indice da barra
//valor_variavel: eh o valor numerico da variavel
tb_variaveis_conhecidas=[];
for i=1:size(dados_numericos_barras)(1)
    //para o caso de ser barra slack (Vtheta) 
    //nesse caso o theta e V sao conhecidos
    if dados_numericos_barras(i,2)==0 
        tb_variaveis_conhecidas ($+1,1)=1;
        tb_variaveis_conhecidas ($,2)=dados_numericos_barras(i,1);                        
        tb_variaveis_conhecidas ($,3)=dados_numericos_barras(i,4);                
        tb_variaveis_conhecidas ($+1,1)=2;
        tb_variaveis_conhecidas ($,2)=dados_numericos_barras(i,1);                        
        tb_variaveis_conhecidas ($,3)=dados_numericos_barras(i,3);                
    end

    //para o caso de ser barra PV
    //nesse caso a tensao V eh conhecida
    if dados_numericos_barras(i,2)==2 
        tb_variaveis_conhecidas ($+1,1)=2;
        tb_variaveis_conhecidas ($,2)=dados_numericos_barras(i,1);                        
        tb_variaveis_conhecidas ($,3)=dados_numericos_barras(i,3);                
    end
    //obs: as barras PQ nao entrama aqui, ja que V e theta sao desconhecidos
end
printf('\n--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------');
printf('\n');





//funcao que procura a variavel em tb_incognitas_valores e em tb_variaveis_conhecidas
//retorna o valor dessa variavel procurada
function y=localizar_variavel(tipo_variavel,barra)
            y=[];
            //procura a variavel (V ou theta)em tb_incognitas
            idx_incognitas_valores = find(tb_incognitas_valores(:,1) == tipo_variavel & tb_incognitas_valores(:,2) == barra); 
            if idx_incognitas_valores <> [] 
                //printf('\ndiferente de vazio na procura por tb_incognitas\ntipo variavel=%f, barra=%f\n', tipo_variavel, barra);
                y=tb_incognitas_valores(idx_incognitas_valores,3);//a resposta da funcao eh o valor da variavel em tb_incognitas_valores
            else
                //printf('\nvazio na procura por tb_incognitas\ntipo variavel=%f, barra=%f\n', tipo_variavel, barra);       
            end
            //printf('\n---------------------');
            //procura a variavel (V ou theta)em tb_variaveis_conhecidas
            idx_variaveis_conhecidas = find(tb_variaveis_conhecidas(:,1) == tipo_variavel & tb_variaveis_conhecidas(:,2) == barra); 
            if idx_variaveis_conhecidas <> [] 
                //printf('\ndiferente de vazio na procura por tb_variaveis_conhecidas \ntipo variavel=%f, barra=%f\n', tipo_variavel, barra);
                y=tb_variaveis_conhecidas(idx_variaveis_conhecidas,3);//a resposta da funcao eh o valor da variavel em tb_variaveis_conhecidas
            else
                //printf('\nvazio na procura por tb_variaveis_conhecidas\ntipo variavel=%f, barra=%f\n', tipo_variavel, barra);
            end
endfunction



//funcao que calcula cada item da matriz jacobiana
//a entrada da funcao sao:
//linha eh a linha da matriz jacobiana numerica (tb_jacobiano_numerico)
//coluna eh a coluna da matriz jacobiana numerica (tb_jacobiano_numerico)
function calcular_jacobiano(linha,coluna)
    
    //printf('\n\ncalcular jacobiano elemento (%d,%d) \n',linha,coluna)
    //printf('******************************************\n');
    
    global tb_jacobiano_numerico;
    //correndo tb_jacobiano_aux procurando equivalencia da entrada de linha e coluna
    for i=1:size(tb_jacobiano_aux)(1)
        if tb_jacobiano_aux(i,1)==linha & tb_jacobiano_aux(i,2)==coluna
            //printf('linha=%d coluna=%d indice=%d\n', linha, coluna, i);
            break; //a 'for' eh parado, com o 'i' contendo a linha de tb_jacobiano_aux com a informacao do item a ser calculado
        end        
    end
    k= tb_jacobiano_aux(i,4); //barra do numerador da derivada parcial
    l= tb_jacobiano_aux(i,6); //barra do denominador da derivada parcial

    delta = []; //recebe o calculo do elemento do jacobiano   
    V_m = [];//eh o valor de tensao da barra que corre no somatorio
    V_k = []; //eh o valor de tensao da propria barra
    V_l = []; //eh o valor de tensao na barra vizinha
    theta_m=[]; //eh o valor de theta da barra que corre no somatorio referente as barras vizinhas
    theta_k=[]; //eh o valor do theta da propria barra
    theta_l=[]; //eh o valor do theta da barra vizinha    

     
    //para submatriz H (P/theta) tipo_equacao=1 tipo_incognita=1
    if tb_jacobiano_aux(i,3)==1 & tb_jacobiano_aux(i,5)==1
        //printf('\nsubmatriz H (P%d/theta%d)\n',k,l);     
        if k==l
            //printf('\nk igual m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            //printf('\n********somatorio********');
            //calculando o termo do somatorio  
            elemento_H = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                if m<>k //pois o somatorio eh para todas as barras vizinhas, mas nao inclui a propria barra
                    V_m = localizar_variavel(2,m);
                    theta_m= localizar_variavel(1,m);
                    //printf('\n valor V_m[%d]=%f',m, V_m);
                    //printf('\n valor theta_m[%d]=%f',m, theta_m);
                    elemento_H= elemento_H+(V_m*((-G(k,m))*sin(theta_k-theta_m)+B(k,m)*cos(theta_k-theta_m)) ); 
                end
            end
            //finalizando o calculo o elemento H para o caso de k=l
            elemento_H = V_k*elemento_H;
            //printf('\nelemento_Hkk = %f', elemento_H)
            //atualizadno a matriz tb_jacobinao_numerico            
            tb_jacobiano_numerico(linha,coluna)=elemento_H;
        end
        
        if k<>l
            //printf('\nk diferente m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            elemento_H = 0;
            V_l = localizar_variavel(2,l);
            theta_l= localizar_variavel(1,l);
            //printf('\n valor V_l[%d]=%f',l, V_l);
            //printf('\n valor theta_l[%d]=%f',l, theta_l);
            
            elemento_H= ( V_k*V_l*((G(k,l))*sin(theta_k-theta_l)-B(k,l)*cos(theta_k-theta_l)) ); 
            //printf('\nelemento_Hkl = %f', elemento_H)
            //atualizadno a matriz tb_jacobiano_numerico            
            tb_jacobiano_numerico(linha,coluna)=elemento_H;
        end
    end
   
    //para submatriz N (P/V) tipo_equacao=1 tipo_incognita=2
    if tb_jacobiano_aux(i,3)==1 & tb_jacobiano_aux(i,5)==2
        //printf('\n\nsubmatriz N (P%d/V%d)\n',k,l);     
        if k==l
            //printf('\nk igual m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            //printf('\n********somatorio********');
            //calculando o termo do somatorio  
            elemento_N = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                if m<>k //pois o somatorio eh para todas as barras vizinhas, mas nao inclui a propria barra
                    V_m = localizar_variavel(2,m);
                    theta_m= localizar_variavel(1,m);
                    //printf('\n valor V_m[%d]=%f',m, V_m);
                    //printf('\n valor theta_m[%d]=%f',m, theta_m);
                    elemento_N= elemento_N+(V_m*((G(k,m))*cos(theta_k-theta_m)+B(k,m)*sin(theta_k-theta_m)) ); 
                end
            end
            //finalizando o calculo o elemento H para o caso de k=l
            elemento_N = 2*V_k*(G(k,k))+elemento_N;
            //printf('\nelemento_Nkk = %f', elemento_N)
            //atualizadno a matriz tb_jacobinao_numerico
            tb_jacobiano_numerico(linha,coluna)=elemento_N;
        end
        
        if k<>l
            //printf('\nk diferente m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            elemento_N = 0;
            V_l = localizar_variavel(2,l);
            theta_l= localizar_variavel(1,l);
            //printf('\n valor V_l[%d]=%f',l, V_l);
            //printf('\n valor theta_l[%d]=%f',l, theta_l);
            
            elemento_N= ( V_k*((G(k,l))*cos(theta_k-theta_l)+B(k,l)*sin(theta_k-theta_l)) ); 
            //printf('\nelemento_Nkl = %f', elemento_N)
            //atualizadno a matriz tb_jacobiano_numerico            
            tb_jacobiano_numerico(linha,coluna)=elemento_N;
        end
    end
    
    //para submatriz M (Q/theta) tipo_equacao=2 tipo_incognita=1
    if tb_jacobiano_aux(i,3)==2 & tb_jacobiano_aux(i,5)==1
        //printf('\n\nsubmatriz M (Q%d/theta%d)\n',k,l);     
        if k==l
            //printf('\nk igual m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            //printf('\n********somatorio********');
            //calculando o termo do somatorio  
            elemento_M = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                if m<>k //pois o somatorio eh para todas as barras vizinhas, mas nao inclui a propria barra
                    V_m = localizar_variavel(2,m);
                    theta_m= localizar_variavel(1,m);
                    //printf('\n valor V_m[%d]=%f',m, V_m);
                    //printf('\n valor theta_m[%d]=%f',m, theta_m);
                    elemento_M= elemento_M+(V_m*((G(k,m))*cos(theta_k-theta_m)+B(k,m)*sin(theta_k-theta_m)) ); 
                end
            end
            //finalizando o calculo o elemento H para o caso de k=l
            elemento_M = V_k*elemento_M;
            //printf('\nelemento_Mkk = %f', elemento_M)
            //atualizadno a matriz tb_jacobinao_numerico
            tb_jacobiano_numerico(linha,coluna)=elemento_M;
        end
        if k<>l
            //printf('\nk diferente m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            elemento_M = 0;
            V_l = localizar_variavel(2,l);
            theta_l= localizar_variavel(1,l);
            //printf('\n valor V_l[%d]=%f',l, V_l);
            //printf('\n valor theta_l[%d]=%f',l, theta_l);
            
            elemento_M= ((-1)*V_k*V_l*((G(k,l))*cos(theta_k-theta_l)+B(k,l)*sin(theta_k-theta_l)) ); 
            //printf('\nelemento_Mkl = %f', elemento_M)
            //atualizadno a matriz tb_jacobiano_numerico            
            tb_jacobiano_numerico(linha,coluna)=elemento_M;
        end
    end
    
    //para submatriz L (Q/V) tipo_equacao=2 tipo_incognita=2
    if tb_jacobiano_aux(i,3)==2 & tb_jacobiano_aux(i,5)==2
        //printf('\n\nsubmatriz L (Q%d/V%d)\n',k,l);     
        if k==l
            //printf('\nk igual m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            //printf('\n********somatorio********');
            //calculando o termo do somatorio  
            elemento_L = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                if m<>k //pois o somatorio eh para todas as barras vizinhas, mas nao inclui a propria barra
                    V_m = localizar_variavel(2,m);
                    theta_m= localizar_variavel(1,m);
                    //printf('\n valor V_m[%d]=%f',m, V_m);
                    //printf('\n valor theta_m[%d]=%f',m, theta_m);
                    elemento_L= elemento_L+(V_m*((G(k,m))*sin(theta_k-theta_m)-B(k,m)*cos(theta_k-theta_m)) ); 
                end
            end
            //finalizando o calculo o elemento H para o caso de k=l
            elemento_L = (-2)*V_k*(B(k,k))+elemento_L;
            //printf('\nelemento_Lkk = %f', elemento_L)
            //atualizadno a matriz tb_jacobinao_numerico
            tb_jacobiano_numerico(linha,coluna)=elemento_L;
        end
        if k<>l
            //printf('\nk diferente m\n');
            //printf('\n valor k=%d', k);            
            //printf('\n valor l=%d', l);                        
               
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);
            //printf('\n valor V_k[%d]=%f',k, V_k);
            //printf('\n valor theta_k[%d]=%f',k, theta_k);
            
            elemento_L = 0;
            V_l = localizar_variavel(2,l);
            theta_l= localizar_variavel(1,l);
            //printf('\n valor V_l[%d]=%f',l, V_l);
            //printf('\n valor theta_l[%d]=%f',l, theta_l);
            
            elemento_L= ( V_k*((G(k,l))*sin(theta_k-theta_l)-B(k,l)*cos(theta_k-theta_l)) ); 
            //printf('\nelemento_Lkl = %f', elemento_L)
            //atualizadno a matriz tb_jacobiano_numerico            
            tb_jacobiano_numerico(linha,coluna)=elemento_L;            
        end
    end
endfunction




//faz o calculo do vetor de funcoes no ponto X_anterior
//
function calcular_vetor_funcoes_F()
    global F;
    //montagem vetor de funcoes
    F = [];
    //correndo a tb_equacoes para identificar as PQ e PV e gerar as equacoes bases
    for i=1:size(tb_equacoes)(1)
        //printf('\ntipo_equacao=%d barra=%d',tb_equacoes(i,1),tb_equacoes(i,2));
        
        //equacoes tipo Pk (para as barras PQ e PV)
        if tb_equacoes(i,1)==1
            //printf('\neh equacao tipo P')
            
            //obtendo Pesp
            idx_Pesp = find(dados_numericos_barras(:,1)==tb_equacoes(i,2));
            Pesp = dados_numericos_barras(idx_Pesp,5);
            //IMPORTANTE
            //esse multiplicacao com -1 eh para barras PQ
            //nao tenho certeza se isso vale para as PV
            //lembrar de testar
            Pesp = Pesp*-1;  
            //printf('\nPesp= %f', Pesp);
            
            k=tb_equacoes(i,2);
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);             
            //calculando o termo do somatorio  
            Somatorio_Pk = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                V_m = localizar_variavel(2,m);
                theta_m= localizar_variavel(1,m);
                //printf('\n valor V_m[%d]=%f',m, V_m);
                //printf('\n valor theta_m[%d]=%f',m, theta_m);
                Somatorio_Pk= Somatorio_Pk+(V_m*((G(k,m))*cos(theta_k-theta_m)+B(k,m)*sin(theta_k-theta_m)) ); 
            end
            //finalizando o calculo de Pk
            Pk = Pesp-V_k*Somatorio_Pk;
            //printf('\nPk = %f \n-------',Pk);
            F($+1,1) = Pk;
        end
        //equacoes tipo Qk (para as barras PQ)
        if tb_equacoes(i,1)==2
            //printf('\neh equacao tipo Q')
            
            //obtendo Qesp
            idx_Qesp = find(dados_numericos_barras(:,1)==tb_equacoes(i,2));
            Qesp = dados_numericos_barras(idx_Qesp,6);
            //IMPORTANTE
            //esse multiplicacao com -1 eh para barras PQ
            //em PV ano era para trocar des sinal, mas fiz isso la em dados_numericos_ramos
            //entao aqui mantem
            Qesp = Qesp*-1;  
            //printf('\nQesp= %f', Qesp);
            
            k=tb_equacoes(i,2);
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);             
            //calculando o termo do somatorio  
            Somatorio_Qk = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                V_m = localizar_variavel(2,m);
                theta_m= localizar_variavel(1,m);
                //printf('\n valor V_m[%d]=%f',m, V_m);
                //printf('\n valor theta_m[%d]=%f',m, theta_m);
                Somatorio_Qk= Somatorio_Qk+(V_m*((G(k,m))*sin(theta_k-theta_m)-B(k,m)*cos(theta_k-theta_m)) ); 
            end
            //finalizando o calculo de Qk
            Qk = Qesp-V_k*Somatorio_Qk;
            F($+1,1) = Qk;            
            //printf('\nQk = %f \n-------',Qk);            
        end
    end
    //printf('\nVetor de funcoes:')
    //disp(F)
endfunction


// tb_jacobiano_numerico
// eh a matriz jacobiana com os valores calculados 
N = size(tb_equacoes)(1); //a tamanho do vetor tb_equacoes é o tamanho de linhas e colunas da matriz jacobiana
tb_jacobiano_numerico= [];
tb_jacobiano_numerico=zeros(N,N); //criando a matriz NxN 





function rodar_fluxo()
    global X_antigo;
    global X_novo;
    global tb_jacobiano_numerico;
    global tb_incognitas_valores;
    
    for i=1:N
        for j=1:N
            calcular_jacobiano(i,j)        
        end
    end
    //printf('\n------------------------------------------------------------\n');
    //printf('tb_jacobiano_numerico')
    //disp(tb_jacobiano_numerico);
        
    //faz parte da metodologia trocar o sinal de todos os elmentos do jacobiano
    tb_jacobiano_numerico = -1*tb_jacobiano_numerico;
        
    calcular_vetor_funcoes_F();
        
    //sequencia de calculo das iteracoes
    X_antigo = tb_incognitas_valores(:,3);
    X_novo = X_antigo-(inv(tb_jacobiano_numerico))*F;
    tb_incognitas_valores(:,3)=X_novo
    
    //printf('\n*************************');
    //printf('\nVetor Variáveis');
    //printf('\n*************************');
    //disp(X_novo);
endfunction

erro=0.0001;
interacoes_max = 30; //numero maximo de iteracoes
for i=1:interacoes_max
    //printf('\n******************');
    //printf('\nIteracao %i',i);
    //printf('\n******************');    
    rodar_fluxo();
    if abs(max(F))< erro //criterio de tolerancia
       break
    end
end

//caso estourar o numero maximo de iteracoes
if i==interacoes_max 
    printf('\n<<ALERTA: O numero maximo de iteracoes foi alcancado>>');
    printf('\n<<Provavel falta de convergencia>>');    
    printf('\n<<Script interrompido>>');    
    abort
end
num_interacoes = i;




//printf('\n*************************');
//printf('\nVetor de Variáveis');
//printf('\n*************************');
//disp(X_novo);



//funcao para calcular:
// Pk e Qk da barra Slack
// Qk das barras PV
//tb_potencias tem a estrutura
// tipo equacao   indice_barra  valor
//tipo equacao: 1 para Pk e 2 para Qk
//indice_barra eh o indice da barra em si
//valor eh o valor de Pk
function calcula_potencias()
    global tb_potencias;

    //correndo a tb_equacoes para identificar as PQ e PV 
    for i=1:size(dados_numericos_barras)(1)
        //insere Pk da barra slack
        if dados_numericos_barras(i,2)==0
            tb_potencias($+1,1) = 1;
            tb_potencias($,2) = dados_numericos_barras(i,1);
            tb_potencias($,3) = 0; //valor inicializa como 0 para ser calculado a frente            
        end
        //insere Qk da barra slack
        if dados_numericos_barras(i,2)==0
            tb_potencias($+1,1) = 2;
            tb_potencias($,2) = dados_numericos_barras(i,1);
            tb_potencias($,3) = 0; //valor inicializa como 0 para ser calculado a frente            
        end
        //insere Qk das barras PV
        if dados_numericos_barras(i,2)==2
            tb_potencias($+1,1) = 2;
            tb_potencias($,2) = dados_numericos_barras(i,1);
            tb_potencias($,3) = 0; //valor inicializa como 0 para ser calculado a frente            
        end
    end    
    
    //vai correr tb_potencias e calculas os Pk's e Qk's
    for i=1:size(tb_potencias)(1)

        //calculo do tipo Pk
        if tb_potencias (i,1)==1

            Pk = 0;
            k=tb_potencias(i,2);
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);             
            Somatorio_Pk = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                V_m = localizar_variavel(2,m);
                theta_m= localizar_variavel(1,m);
                //printf('\n valor V_m[%d]=%f',m, V_m);
                //printf('\n valor theta_m[%d]=%f',m, theta_m);
                Somatorio_Pk= Somatorio_Pk+(V_m*((G(k,m))*cos(theta_k-theta_m)+B(k,m)*sin(theta_k-theta_m)) ); 
            end
            //finalizando o calculo de Pk
            Pk = V_k*Somatorio_Pk;
            tb_potencias(i,3)=Pk; //insere o valor de Pk em tb_potencias
        end
        

        //calculo do tipo Qk
        if tb_potencias (i,1)==2

            Qk = 0;
            k=tb_potencias(i,2);
            V_k = localizar_variavel(2,k);
            theta_k= localizar_variavel(1,k);             
            Somatorio_Qk = 0;
            //correndo todas as barras
            for j=1:size(dados_numericos_barras)(1)
                m= dados_numericos_barras (j,1);
                V_m = localizar_variavel(2,m);
                theta_m= localizar_variavel(1,m);
                //printf('\n valor V_m[%d]=%f',m, V_m);
                //printf('\n valor theta_m[%d]=%f',m, theta_m);
                Somatorio_Qk= Somatorio_Qk+(V_m*((G(k,m))*sin(theta_k-theta_m)-B(k,m)*cos(theta_k-theta_m)) ); 
            end
            //finalizando o calculo de Qk
            Qk = V_k*Somatorio_Qk;
            tb_potencias(i,3)=Qk; //insere o valor de Qk em tb_potencias
        end
    end    
endfunction

calcula_potencias();
//printf('\ntb_potencias');
//disp(tb_potencias)

//vizualizacao das variaveis que foram calculados pela resolucao do fluxo
function vizualizar_vetor_variaveis()
    
    printf('\n+------------------------------------+');
    printf('\n|    Vetor Variaveis Calculadas      |');
    printf('\n+----------+-------------------------+');
    printf('\n| Variavel |        Valor            |');
    printf('\n+----------+-------------------------+');
    
    for i=1:size(tb_incognitas_valores)(1)
        variavel_string = [];
        if tb_incognitas_valores(i,1)==1 //variavel tipo theta
            variavel_string(1,1)='θ';
        end    
        if tb_incognitas_valores(i,1)==2 //variavel tipo V
            variavel_string(1,1)='V';
        end    
        variavel_string(1,1)=variavel_string(1,1)+string(tb_incognitas_valores(i,2));
        printf('\n|%5s     |%18.8f       |',variavel_string(1,1),tb_incognitas_valores(i,3))
    end
    printf('\n+----------+-------------------------+');
endfunction



//vizualizacao das potencias que foram calculados no subsistemas 2
function vizualizar_potencias()
    
    printf('\n+------------------------------------+');
    printf('\n|    Potencias Calculadas            |');
    printf('\n+----------+-------------------------+');
    printf('\n| Potência |        Valor            |');
    printf('\n+----------+-------------------------+');
    
    for i=1:size(tb_potencias)(1)
        
        variavel_string = [];
        if tb_potencias(i,1)==1 //potencia tipo Pk
            variavel_string(1,1)='P';
        end    
        if tb_potencias(i,1)==2 //potencia tipo Qk
            variavel_string(1,1)='Q';
        end    
        variavel_string(1,1)=variavel_string(1,1)+string(tb_potencias(i,2));
        printf('\n|%5s     |%18.8f       |',variavel_string(1,1),tb_potencias(i,3))
    end
    printf('\n+----------+-------------------------+');
endfunction



//vizualizacao dos resultados
function vizualizar_resultados()
    
    printf('\n+------------------------------------------------+');
    printf('\n|   Resultados  Metodo de Newton Raphson         |');
    printf('\n+----------+-------------------+-------+---------+-----------------+-----------------+');
    printf('\n|   Barra  |   Módulo Tensao   | Angulo (graus)  | Pot. Ativa (P)  | Pot. Reativa(Q) |');
    printf('\n+----------+-------------------+-----------------+-----------------+-----------------+');
    
    
    for i=1:size(dados_numericos_barras)(1)
        
        barra = 0;
        modulo_tensao = 0;
        angulo_gras =0;


        pot_ativa=0;
        pot_reativa=0;
                        
        barra = dados_numericos_barras(i,1)
        modulo_tensao = localizar_variavel(2,barra);
        angulo_graus = localizar_variavel(1,barra);
        angulo_graus = (angulo_graus)*180/(%pi); //convertendo de radianos para graus                  
        
        //*************potencia ativa****************
        //caso de ser barra PQ ou PV
        //o valor ja esta em dados_numericos_barras
        if dados_numericos_barras(i,2)==1|dados_numericos_barras(i,2)==2
            pot_ativa = dados_numericos_barras(i,5);
            pot_ativa  = pot_ativa*(-1);//troca de sinal para ter sentido fisico e bater com a convensao de potencia liquida 
        end
        //caso de ser barra slack
        //o valor esta em tb_potencias
        if dados_numericos_barras(i,2)==0
            idx_potencia = find(tb_potencias(:,1) == 1 & tb_potencias(:,2) == barra); 
            pot_ativa = tb_potencias(idx_potencia,3);
        end


        //*************potencia reativa****************
        //caso de ser barra PQ 
        //o valor ja esta em dados_numericos_barras
        if dados_numericos_barras(i,2)==1
            pot_reativa = dados_numericos_barras(i,6);
            pot_reativa  = pot_reativa*(-1);//troca de sinal para ter sentido fisico e bater com a convensao de potencia liquida 
        end
        //caso de ser barra slack ou PV
        //o valor esta em tb_potencias
        if dados_numericos_barras(i,2)==0|dados_numericos_barras(i,2)==2
            idx_potencia = find(tb_potencias(:,1) == 2 & tb_potencias(:,2) == barra); 
            pot_reativa = tb_potencias(idx_potencia,3);
        end
        printf('\n|%5d     |%15.8f    |%15.8f  |%15.8f  |%15.8f  |', barra, modulo_tensao ,angulo_graus , pot_ativa, pot_reativa);        
    end
    printf('\n+----------+-------------------+-----------------+-----------------+-----------------+');
endfunction



vizualizar_vetor_variaveis();
vizualizar_potencias();
vizualizar_resultados();
printf('\nIteracoes=%d',num_interacoes );
printf('\nErro: %f',erro);
