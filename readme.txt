README pour le code maghraoui-hida.c


Organisation du code

Le fichier maghraoui-hida.c est organisé autour de plusieurs composants clés :
1.        Déclarations de Structures et Types :
•        FuncPtr: Type pointeur sur une fonction prenant deux double et un int et retournant un double.
•        Schema: Structure stockant les paramètres du maillage, des vitesses et des fonctions de vitesse vx et vy.
2.        Fonctions de Vitesse (v_x, v_y): Fonctions pour définir la vitesse en différents cas testés.
3.        Fonction max : Calcule le maximum d'une fonction sur un domaine, utilisé pour déterminer le pas de temps selon la condition CFL.
4.        Initialisation de Schéma : Initialise les paramètres du schéma.
5.        Produit Matrice-Vecteur : Implémente différents schémas numériques pour le calcul matriciel.
6.        BiCGSTAB : Algorithme pour la résolution de systèmes linéaires Ax = b via la méthode Bi-CG stabilisée.
7.        Fonctions auxiliaires : Pour manipuler des vecteurs (somme, différence, produit scalaire, etc.).
8.        Fonctions de Conditions Initiales : Pour différents cas de test, comme la translation d'une gaussienne ou d'un cylindre.
9.        Fonction principale (main) : Permet de sélectionner les paramètres de simulation, initialise les schémas et lance la simulation.


Compilation du code
Pour compiler le code, utilisez la commande suivante dans votre terminal :
gcc -o run maghraoui-hida.c -lm
Cette commande compile le code source en utilisant le compilateur GCC, lie la bibliothèque mathématique (-lm) et crée un exécutable nommé run.


Exécution du programme
Pour exécuter le programme, vous devez :
1.        Lancer l'exécutable généré :
./run
2.        Le programme vous demandera de choisir entre différents schémas numériques et cas de test à simuler.
3.        Saisissez les options souhaitées en suivant les instructions à l'écran.


Visualisation des résultats
Les résultats de la simulation sont écrits dans des fichiers situés dans le répertoire ./Results. Pour visualiser ces résultats sous forme graphique :
1.        Ouvrez gnuplot dans votre terminal :
gnuplot
2.        Chargez le script de tracé approprié :
load "script.gnuplot"
Dans la boucle du fichier gnuplot, augmentez l'itération finale "égale à 200" pour les solutions dans plus d'instants 
