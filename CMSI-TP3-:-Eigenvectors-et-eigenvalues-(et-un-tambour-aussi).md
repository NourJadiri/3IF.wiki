L'objectif de ce TP est d'utiliser les valeurs propres d'une matrice pour modéliser l'évolution de l'altitude des différents points d'un tambour.

# Extraction des eigenvalues et eigenvectors d'une matrice 
La première étape consiste à trouver un moyen d'extraire les valeurs propres d'une matrice. Pour ce faire, nous allons utiliser la méthode des "puissances itérées".
La suite qui définit le vecteur propre dont la valeur propre a le plus grand module est définie comme suit :
$$x_{n+1} = {A.x_{n}}/{||A.x_{n}||}$$
On arrête cette méthode au moment où on atteint le degré de convergence souhaité.
Attention tho, la matrice doit avoir des eigenvalues réelles pour que ça converge.
La définition de la fonction de qui effectue l'algorithme de puissance itérée se présente alors comme suit:
```Matlab
function [eigVec,eigVal] = puissance_iteree(M)
    % Initialisation de X_old à une valeur arbitraire 
    X_old = rand(size(M,1),1);
    err = inf;
    
    while err > 1e-6
        
        % On fait bouger le vecteur pour chercher le eigenVector
        eigVec = M * X_old;
        
        % On choisit un indice ou la coordonnée n'est pas nulle
        [~,i] = max(abs(X_old));
        
        % On calcule lambda (le coeff de proportionalité entre le vecteur
        % input et le vecteur output)
        lambda = eigVec(i)/X_old(i);
        
        % On check si les deux vecteurs sont égaux
        err = max(abs(lambda*X_old - eigVec));
        
        % Puis on normalise le eigenVector
        eigVec = eigVec / norm(eigVec);

        X_old = eigVec;
    end

    eigVal = lambda;

end

```
Chercher la valeur propre avec le plus grand module, ainsi que le vecteur propre qui lui est associé se fait alors par l'appel de cette fonction sur une Matrice A. 
```Matlab
[dominant_eigenvector,dominant_eigenvalue] = puissance_iteree(A)
```

A ce niveau là, on a seulement la valeur propre avec le plus grand module. Il faudra par conséquent coupler la puissance itérée à la méthode de déflation de Wielandt, qui permettra d'extraire toutes les valeurs propres de notre matrice.
Cette méthode suit le principe suivant : 

* si A est une matrice avec des valeurs propres $\lambda_{1} , \lambda_{2} , \lambda_{3} ... \lambda{n}  ~ tq ~ (\forall i \in [1 , n-1])~ |\lambda_{i+1}| > |\lambda{i}|$ 

* les vecteurs propres colonnes associés à ces valeurs propres sont $c_1 , c_2 , ... c_n$

* les vecteurs propres lignes associés à ces valeurs propres sont $l_1 , l_2 , ... l_n$

Alors la matrice $A - \lambda_1 . \frac{c_1 . l_1}{l_1 . c_1}$ admet comme valeurs propres $0 , \lambda_2 , \lambda_3... , \lambda_n$

L'algorithme de déflation sera implémenté en prenant comme paramètre une matrice M, et un rang _rank_ qui va déterminer le nombre de eigenValues (et du coup de eigeinVectors) qu'on veut obtenir. Par exemple, appeler _deflation(M,5)_ me retournera les 5 premiers eigenVector et eigenValues de M.

```Matlab
function [eigVecs , eigVals] = deflation(M,rank)
    
    % Protection contre les petits malins qui mettront un rank supérieur au rang de la matrice
    if rank > size(M,1)
        err("Rank of the matrix exceeded");
    end

    % Vecteur qui stockera mes eigenvalues
    eigVals = zeros(rank,1);
    
    % Matrice qui va stocker mes eigenvectors
    eigVecs = zeros(size(M,1),rank);
    
    for i = 1:rank
        % On calcule le eigenvector d'indice i et sa eigenvalue associée
        [c,eigVals(i)] = puissance_iteree(M);

        % On stock le eigenvector i dans la matrice des eigenvectors
        eigVecs(:,i) = c;
        l = c';

        % Update de la matrice pour trouver le prochaine eigenvector
        M = M - (eigVals(i) * (c*l)/(l*c));    
    end
end
```

La fonction qui extrait les eigenvectors et eigenvalues d'une matrice n'est autre que deflation mais au rang de la matrice, AKA size(M,1)

```Matlab
function [eigVecs,eigVals] = eig_2(M)
    % Suffit d'appeler déflation mais pour toute la matrice
    [eigVecs,eigVals] = deflation(M,size(M,1));

end
```
# Modélisation des vibrations élémentaires d'un tambour

La deuxième partie consitera à modéliser les vibration élémentaires d'un tambour. L'approche sera similaire par rapport à celle du TP2.
D'abord on crée une matrice qui définit la surface du tambour qu'on étudie.
```Matlab
lines = 20;
columns = 50;

tambour = ones(lines,columns);

% Coté gauche
tambour(:,1) = 0;

% Coté supérieur droit
tambour(1,26:end) = 0;

% Coté droit
tambour(:,end) = 0;

% Coté inférieur gauche
tambour(end , 1:24) = 0;

tambour(8:10,20:30) = 0;
B = reshape(tambour',lines*columns,1);

T = zeros(lines*columns);

for i = 1 : size(T,1)
    if B(i) == 0
        T(i,i) = 1;
    else
        % Bord supérieur
        if i < 26
            T(i , i) = -3;
            T(i , i-1) = 1;
            T(i , i + 1) = 1;
            T(i , i + columns) = 1;

        % Bord inférieur sauf partie grasse
        elseif i > 974
            T(i,i) = -3;
            T(i,i-1) = 1;
            T(i , i+1) = 1;
            T(i , i-50) = 1;
        else
            T(i,i) = -4;
            T(i , i-1) = 1;
            T(i , i+1) = 1;
            T(i , i-columns) = 1;
            T(i , i+columns) = 1;
        end
    end
end
```
En temps normal, pour calculer le Laplacien d'une fonction, on pourrait se contenter de la matrice précédente. Cependant, on cherche à résoudre l'équation $\Delta u = -\lambda u$ , qu'on peut réecrire $-\Delta u = \lambda u$.

Comme on a pu le voir dans le TP2, $\Delta u$ peut s'écrire sous forme matricielle $A.U$, ce qui nous donne l'équation vectorielle finale à résoudre $-A.U = \lambda u$.

Cela revient alors à chercher les valeurs propres de la matrice $-A$. On rajoute alors la ligne ci-dessous, afin de pouvoir directement utiliser les méthodes qu'on a codé auparavant pour retrouver les différents $\lambda_i$.
```Matlab
T = -T; % Cuz on résout Delta(U) = -aU
```
Dans les questions du sujets, on nous demande de chercher les 80 plus petites eigenvalues de notre matrice. Pour cela on utilise un principe simple mais intéressant des valeurs propres
* Une matrice M et son inverse $M^{-1}$ auront les mêmes eigenvectors, sauf que vu que, pour u un vecteur propre de M $M.u = \lambda . u$, on aura $M^{-1} . u = \frac{1}{\lambda} . u$.
Il suffira alors d'appliquer la déflation de Wielandt sur l'inverse de notre matrice, ce qui nous donnera ses plus grandes eigenvalues. En prenant l'inverse de ces dernières, on obtient les plus petites eigenvalues de notre matrice de base.
```Matlab
function [eigVecs , eigVals] = deflation_inverse(M,rank)

    [eigVecs,eigVals] = deflation(inv(M),rank);

    eigVals = 1 ./eigVals;
end
```
Et a la fin, on est capable de répondre aux questions posées :)

```Matlab
% Chercher les 25 plus grandes eigenvalue
[eigVecs_25,eigVals_25] = deflation(T,25)

% Chercher les 80 plus petites eigenvalues
[eigVecs_80,eigVals_80] = deflation_inverse(T,80)

% Et on cherche la valeur la plus proche de 0.73
[closest_value_to_73,index] = closest_value_to(0.73,eigVals_80)
```

Pour la recherche de la eigenvalue dont le module est le plus proche de 0.73, plusieurs approches sont considérables. J'ai décidé d'utiliser une recherche par dicothomie (vu que le tableau des eigenvalues est trié par module des eigenvalues). L'implémentation de la fonction n'est pas nécéssaire à la compréhension, mais pour les plus curieux la voici : 
```Matlab
function [val,index] = closest_value_to(x,vector)

% val : valeur la plus proche trouvée de x dans le vector
% index : l'indice de cette valeur
% Je me suis dit ça peut être fun de faire une recherche par dichotomie vu
% que les valeurs sont triées hihi :)
       
    
    % Juste pour faire gaffe aux eigenvalues qui seraient négatives (elles sont triées par module seulement)
    % -1 a un plus grand module que 0.23 alors que ce dernier est plus grand que -1)
    vector_positif = abs(vector);

    a = 0;
    b = size(vector_positif,1);
    % On se place au milieu de notre vecteur first

    i = fix((a+b)/2);
    i_old = 0;
    
    % On itère tant qu'on change d'indice
    while i_old ~= i
        
        i_old = i;
        
        % Si le nombre dont je cherche la plus proche valeur est "à droite"
        % de vector(i)
        if x > vector_positif(i)

            % Alors je reduis mon intervalle à [i , b]
            a = i;
        else 
            % Sinon je le réduis à [a , i]
            b = i;
        end
        
        % On update i pour la prochaine itération (on le place au milieu)
        i = fix((a+b)/2);
    end
    
    % Au final on aura un intervalle au minimum de la forme [k , k+1], on
    % choisit la valeur la plus proche
    if abs(x - vector_positif(a)) < abs(x - vector_positif(b))
        val = vector_positif(a);
        index = a;
    else
        val = vector_positif(b);
        index = b;
    end
end
```
## Vibrations du tambour

Pour modéliser les vibrations des fréquences demandées, on va d'abord rassembler tous les eigenvectors trouvés dans une matrice cool.
```Matlab
eigVecsToSurf = [eigVecs_25 eigVecs_80] % En théorie je devrais rajouter celle de la eigenvalue la plus proche de 0.73, mais on sait déja qu'elle est présente dans eigVecs_80
```

Then on modélise les eigenVectors obtenus sous forme de surface, qui donnera la shape du tambour, pour une fréquence (eigenvalue) donnée.
```Matlab
for i = 1 : size(eigVecsToSurf,2) 
    surf(reshape(eigVecsToSurf(:,i),[50,20])');
    pause(.1);
end
```

L'animation est cool 

![animation](https://user-images.githubusercontent.com/100280446/202046731-716e8d19-5d44-4092-8900-f20b54f02123.gif)

Perso, je trouve que certaines vibrations look vraiment cursed (et donc pas physiquement plausibles), en particulier pour les basses fréquences qui correspondent à des eigenval égales à -1. En effet, les eigenvalues définissent des fréquences, qui ne peuvent pas être négative. Cependant, si on essaie d'extraire les 1000 eigenvalues de notre matrice du Laplacien, on verra que sur une certaine plages d'indices, on a -1 qui apparait comme eigenvalue, qui dont pourrait signifier "une fréquence négative", d'où la forme bizarre du tambour...
Où peut être qu'on s'est foiré quelque part who knows :DD

