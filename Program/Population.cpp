/*  ---------------------------------------------------------------------- //
    Hybrid Genetic Search for Arc Routing Problems -- HGS-CARP
    Copyright (C) 2016 Thibaut VIDAL

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
//  ---------------------------------------------------------------------- */

#include "Population.h"
#include <stdexcept>

// Make up to params->mu random draws. An infeasible draw inserts both the
// original candidate and the result of the repair attempt.
Population::Population(Params * params) : Population(params->mu, params)
{
}

// Initially performs zero random draws
Population::Population(Params * params, const std::vector<std::vector<int>>& initialTours)
	: Population(0, params)
{
	// Load initial tours into trainer. trainer provides the structures needed to load and score the seed.
	loadInitialTours(initialTours, /*requireFeasible=*/true);
	// addIndividu stores a copy into feasible subpopulation, enabling the trainer to be reused for generating other individuals.
	addIndividu(trainer);

	// The provided individual takes the place of one random draw and satisfies a feasibility-only search.
	if (!params->isSearchingFeasible)
	{
		generateInitialIndividuals(params->mu - 1);
	}
}

Population::Population(Params * params, const std::vector<std::vector<std::vector<int>>>& initialPopulation)
	: Population(0, params)
{
  if (initialPopulation.size() > params->mu + params->lambda) {
    throw std::runtime_error("initialPopulation.size() > params->mu + params->lambda. If we want to allow this, then we need to incorporate survivor selection in this constructor.");
  }
	for (const auto& initialTours : initialPopulation)
	{
		loadInitialTours(initialTours, /*requireFeasible=*/false);
		// Use the usual cost ordering and retain every supplied individual at initialization.
		placeIndividu(trainer->estValide ? valides : invalides, trainer);
	}
}

Population::Population(int randomCount, Params * params) : params(params)
{
	valides = new SousPop();
	invalides = new SousPop();
	valides->nbIndiv = 0 ;
	invalides->nbIndiv = 0 ;

	// Create the trainer
	trainer = new Individu (params,true) ;
	delete trainer->localSearch ;
	trainer->localSearch = new LocalSearch(params,trainer) ; // Initialize the LS structure

	// Creating the initial populations
	generateInitialIndividuals(randomCount);

	for (int index = 0; index < 50; ++index)
	{
		listeValiditeCharge.push_back(index % 2 == 0);
		listeValiditeTemps.push_back(index % 2 == 0);
	}
}

// Loop for generating random individuals from the original code
void Population::generateInitialIndividuals(int randomCount)
{
	Individu * randomIndiv;
	double originalPenaltyCapa, originalPenaltyLength;
	bool feasibleFound = false;

	for (int individualIndex = 0; individualIndex < randomCount && (!params->isSearchingFeasible || !feasibleFound); ++individualIndex)
	{
		// Generate and educate a random individual, then add it to the appropriate subpopulation.
		randomIndiv = new Individu(params, true);
		education(randomIndiv);
		addIndividu(randomIndiv) ;
    // The following line used to be uncommented.
    // updateNbValides(randomIndiv);
    // The above line pushes an element to listeValiditeCharge, then pops the front element, and does the same for listeValiditeTemps.
    // However, since both of those vectors are empty currently, the line had no effect in the original code, where no initial population member could be provided.
    // When we provide an initial population member, the line would have an effect, since listeValiditeCharge and listeValiditeTemps are initialized before the line is executed, rather than after.
    // Hence we are no longer using the line
		if (!randomIndiv->estValide)
		{
			// Try to repair the candidate under stronger penalties. Evaluate the
			// repaired candidate again with the original penalties before inserting it.
			originalPenaltyCapa = params->penalityCapa ;
			originalPenaltyLength = params->penalityLength ;
			params->penalityCapa *= 10 ;
			params->penalityLength *= 10 ;

			trainer->recopieIndividu(trainer,randomIndiv);
			trainer->generalSplit();
			trainer->updateLS();
			trainer->localSearch->runSearchTotal();
			trainer->updateIndiv();
			params->penalityCapa = originalPenaltyCapa ;
			params->penalityLength = originalPenaltyLength ;
			trainer->generalSplit();
			trainer->recopieIndividu(randomIndiv,trainer);
			addIndividu(randomIndiv) ;
		}
		if (randomIndiv->estValide) {
      feasibleFound = true ;
      // std::cout << "Generated feasible random individual with cost " << randomIndiv->coutSol.distance << std::endl;
    }
		delete randomIndiv ;
	}
}

void Population::loadInitialTours(const std::vector<std::vector<int>>& initialTours, bool requireFeasible)
{
	const int day = 1;
	const int vehicleCount = params->nombreVehicules[day];
	auto& giantTour = trainer->chromT[day];
	giantTour.clear();
	// The ending index (exclusive) of route at index routeIndex is at routeEnds[routeIndex + 1]. The start index (inclusive) is at routeEnds[routeIndex]
	std::vector<int> routeEnds{0};
	std::vector<bool> visited(params->nbClients + params->nbDepots, false);
	for (const auto& tour : initialTours)
	{
		// Depot visits are implicit in the route representation.
		auto customer = tour.begin();
		auto tourEnd = tour.end();
		if (customer != tourEnd && *customer == 0)
		{
      throw std::runtime_error("Depot should not be included explicitly in initial tours");
		}
		if (customer != tourEnd && tour.back() == 0)
		{
      throw std::runtime_error("Depot should not be included explicitly in initial tours");
		}
		if (customer == tourEnd)
		{
      // Empty tour
			continue;
		}
		for (; customer != tourEnd; ++customer)
		{
			if (*customer < params->nbDepots || *customer >= params->nbClients + params->nbDepots
				|| visited[*customer])
			{
				throw std::invalid_argument("Initial tours must visit each customer cluster exactly once");
			}
			visited[*customer] = true;
			giantTour.push_back(*customer);
		}
		routeEnds.push_back(static_cast<int>(giantTour.size()));
	}

	const int routeCount = static_cast<int>(routeEnds.size()) - 1;
	if (giantTour.size() != static_cast<std::size_t>(params->nbClients) || routeCount > vehicleCount)
	{
		throw std::invalid_argument("Initial tours must cover all customer clusters using the available fleet");
	}

	trainer->coutSol = CoutSol();
	trainer->coutSol.routes = routeCount;
	// Store unused vehicles before the supplied routes. In Split's predecessor
	// layout, pred maps each vehicle's route end offset back to its start offset.
	const int emptyVehicles = vehicleCount - routeCount;
	for (int vehicleIndex = 0; vehicleIndex < vehicleCount; ++vehicleIndex)
	{
		if (vehicleIndex < emptyVehicles)
		{
      // pred uses one-based indexing for vehicles
			trainer->pred[day][vehicleIndex + 1][0] = 0;
			continue;
		}

		const int routeIndex = vehicleIndex - emptyVehicles;
		const int routeStart = routeEnds[routeIndex];
		const int routeEnd = routeEnds[routeIndex + 1];
		trainer->pred[day][vehicleIndex + 1][routeEnd] = routeStart;

		// Score this exact route with the same sequence evaluator used by Split.
		Vehicle * vehicle = &params->ordreVehicules[day][vehicleIndex];
		SeqData * depot = trainer->seq[routeStart];
    // At the iteration for any route that isn't the first, trainer->seq[routeStart] currently contains data for the previous route, and thus so does the depot variable. depot->initialization thus resets the data to represent a route staying at the depot
		depot->initialisation(vehicle->depotNumber, params, trainer, day, false);
		for (int customerIndex = routeStart; customerIndex < routeEnd; ++customerIndex)
		{
			trainer->seq[customerIndex + 1]->concatOneAfter(
				trainer->seq[customerIndex], giantTour[customerIndex], trainer, day);
		}
		double distance;
		double lengthViolation;
		double capacityViolation;
		trainer->coutSol.evaluation += depot->evaluation(trainer->seq[routeEnd], depot, vehicle,
			distance, lengthViolation, capacityViolation);
		trainer->coutSol.distance += distance;
		trainer->coutSol.lengthViol += lengthViolation;
		trainer->coutSol.capacityViol += capacityViolation;
	}
	trainer->estValide = trainer->coutSol.capacityViol <= 1.e-8 && trainer->coutSol.lengthViol <= 1.e-8;
	if (requireFeasible && !trainer->estValide)
	{
		throw std::invalid_argument("Initial tours must be feasible");
	}

	trainer->isFitnessComputed = true;
	trainer->hasInitialRouteBoundaries = true;
	// Derive route starts and customer adjacency from the stored boundaries.
	trainer->measureSol();
	trainer->computeSuivants();
  std::cout << "Added provided tour set to population, with cost " << trainer->coutSol.distance << std::endl;
}

Population::~Population()
{
	int size ;
	if (valides != NULL)  
	{
		size = (int)valides->individus.size() ;
		for (int i=0 ; i < size ; i++) delete valides->individus[i] ;
		delete valides ;
	}

	if (invalides != NULL)  
	{
		size = (int)invalides->individus.size() ;
		for (int i=0 ; i < size ; i++) delete invalides->individus[i] ;
		delete invalides ;
	}
	delete trainer ;
}

void Population::evalExtFit(SousPop * pop)
{
	int temp ;
	vector <int> classement ;
	vector <double> distances ;

	for (int i = 0 ; i < pop->nbIndiv ; i++ )
	{
		classement.push_back(i) ;
		distances.push_back(pop->individus[i]->distPlusProche(params->nbCountDistMeasure)) ;
	}

	// Ranking the individuals in terms of contribution to diversity
	for (int n = 0 ; n < pop->nbIndiv ; n++ )
	{
		for (int i = 0 ; i < pop->nbIndiv - n - 1 ; i++ )
		{
			if ( distances[classement[i]] < distances[classement[i+1]] - 0.000001 )
			{
				temp = classement[i+1] ;
				classement[i+1] = classement[i] ;
				classement[i] = temp ;
			}
		}
	}

	// Computing the biased fitness
	for (int i = 0 ; i < pop->nbIndiv ; i++ )
	{
		pop->individus[classement[i]]->divRank = (float)i/(float)(pop->nbIndiv-1) ;
		pop->individus[classement[i]]->fitRank = (float)classement[i]/(float)(pop->nbIndiv-1) ;
		pop->individus[classement[i]]->fitnessEtendu = pop->individus[classement[i]]->fitRank + ((float)1.0-(float)params->el/(float)pop->nbIndiv) * pop->individus[classement[i]]->divRank ;
	}
}

int Population::addIndividu (Individu * indiv)
{
	SousPop * souspop ;
	int k, result ;

	if ( indiv->estValide ) souspop = valides ;
	else souspop = invalides ;

	result = placeIndividu(souspop,indiv);

	// Keeping only the survivors if the maximum size of the population has been reached. The result != -1 check seems unnecessary. It was in Vidal's original code for some reason
	if (result != -1 && souspop->nbIndiv > params->mu + params->lambda )
	{
		while ( souspop->nbIndiv > params->mu)
		{
			k = selectCompromis(souspop);
			removeIndividu(souspop,k);
		}
	}
	return result ;
}

int Population::addAllIndividus (Population * pop)
{
	Individu * randomIndiv ;
	randomIndiv = new Individu (params,1.0);

	for (int i=0 ; i<pop->valides->nbIndiv ; i++)
	{
		randomIndiv->recopieIndividu(randomIndiv,pop->valides->individus[i]);
		education(randomIndiv);
		addIndividu(randomIndiv);
	}

	for (int i=0 ; i<pop->invalides->nbIndiv ; i++)
	{
		randomIndiv->recopieIndividu(randomIndiv,pop->invalides->individus[i]); 
		education(randomIndiv);
		addIndividu(randomIndiv);
	}

	delete randomIndiv ;
	return 1 ;
}

void Population::updateProximity (SousPop * pop, Individu * indiv)
{
	for (int k=0 ; k < pop->nbIndiv ; k++)
	{
		if (pop->individus[k] != indiv) 
		{
			pop->individus[k]->addProche(indiv);
			indiv->addProche(pop->individus[k]);
		}
	}
}

bool Population::fitExist ( SousPop * pop, Individu * indiv )
{
	int count = 0 ;
	double distance = indiv->coutSol.evaluation ;
	for (int i=0 ; i < (int)pop->nbIndiv ; i++ )
	{
		if (pop->individus[i]->coutSol.evaluation >= (distance - 0.01) && pop->individus[i]->coutSol.evaluation <= (distance + 0.01))
			count ++ ;
	}
	if (count <= 1) return false ;
	else return true ;
}

void Population::diversify(const std::function<void(const Individu*)>& recordBest)
{
	Individu * randomIndiv ;
	double temp = params->penalityCapa ;
	double temp2 = params->penalityLength ;

	const int survivorCount = static_cast<int>(0.3 * params->mu);
	while (valides->nbIndiv > survivorCount)
	{
		removeIndividu(valides, valides->nbIndiv - 1);
    // Originally, the code had the following lines instead of the above line
    // delete valides->individus[valides->nbIndiv-1] ;
    // valides->individus.pop_back();
    // valides->nbIndiv -- ;
    // However, this does not update plusProches, which is why codex replaced the lines.
	}

	while (invalides->nbIndiv > survivorCount)
	{
		removeIndividu(invalides, invalides->nbIndiv - 1);
    // Codex replaced preexisting lines with the above line for same reason as the loop
    // before this one
	}

	for (int i=0 ; i < params->mu ; i++ )
	{
		randomIndiv = new Individu (params,true);
		education(randomIndiv);
		if (recordBest)
		{
			recordBest(randomIndiv);
		}
		addIndividu(randomIndiv) ;
		updateNbValides(randomIndiv);
		if (!randomIndiv->estValide) 
		{
			temp = params->penalityCapa ;
			temp2 = params->penalityLength ;

			params->penalityCapa *= 50 ;
			params->penalityLength *= 50 ;

			trainer->recopieIndividu(trainer,randomIndiv);
			trainer->generalSplit();
			trainer->updateLS();
			trainer->localSearch->runSearchTotal();
			trainer->updateIndiv();
			params->penalityCapa = temp ;
			params->penalityLength = temp2 ;
			trainer->generalSplit();
			trainer->recopieIndividu(randomIndiv,trainer);
			if (recordBest)
			{
				recordBest(randomIndiv);
			}
			addIndividu(randomIndiv) ;
		}
		delete randomIndiv ;
	}
}

void Population::clear()
{
	while ( valides->nbIndiv > 0)
	{
		delete valides->individus[valides->nbIndiv-1] ;
		valides->individus.pop_back();
		valides->nbIndiv -- ;
	}

	while ( invalides->nbIndiv > 0)
	{
		delete invalides->individus[invalides->nbIndiv-1] ;
		invalides->individus.pop_back();
		invalides->nbIndiv -- ;
	}
}

int Population::placeIndividu(SousPop * pop, Individu * indiv)
{
	Individu * monIndiv = new Individu (params,false) ;
	monIndiv->recopieIndividu (monIndiv , indiv) ;

	bool placed = false ;
	int i = (int)pop->individus.size()-1 ;
	pop->individus.push_back(monIndiv);
	while ( i >= 0 && !placed )
	{
		if (pop->individus[i]->coutSol.evaluation >= indiv->coutSol.evaluation + 0.001 )
		{
			pop->individus[i+1] = pop->individus[i] ;
			i -- ;
		}
		else
		{
			pop->individus[i+1] = monIndiv ;
			placed = true ;
			pop->nbIndiv ++ ;
			updateProximity (pop, pop->individus[i+1]);
			return i+1 ; // success
		}
	}
	if (!placed)
	{
		pop->individus[0] = monIndiv ;
		placed = true ;
		pop->nbIndiv ++ ;
		updateProximity (pop, pop->individus[0]);
		if (pop == valides) timeBest = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now()-params->debut_time).count()/1.0e9;
		return 0 ; // success
	}
	throw string ("erreur placeIndividu") ;
	return -3 ;
}

void Population::removeIndividu(SousPop * pop, int p)
{
	Individu * partant = pop->individus[p];

	// Placing the individual at the end
	for ( int i=p+1 ; i < (int)pop->individus.size() ; i++ )
		pop->individus[i-1] = pop->individus[i] ;

	// Removing it from the population
	pop->individus.pop_back();
	pop->nbIndiv -- ;

	// Removing it from the proximity structures
	for (int i=0 ; i < pop->nbIndiv ; i++ )
		pop->individus[i]->removeProche(partant);

	delete partant ;
}

void Population::validatePen (SousPop * souspop)
{
	Individu * indiv ;

	// Updating Individual Evaluations
	for (int i = 0 ; i < souspop->nbIndiv ; i++)
		souspop->individus[i]->coutSol.evaluation = souspop->individus[i]->coutSol.distance 
		+ params->penalityCapa * souspop->individus[i]->coutSol.capacityViol
		+ params->penalityLength * souspop->individus[i]->coutSol.lengthViol ;

	for (int i = 0 ; i < souspop->nbIndiv ; i++)
	{
		for (int j = 0 ; j < souspop->nbIndiv - i - 1; j++)
		{
			if (souspop->individus[j]->coutSol.evaluation >= souspop->individus[j+1]->coutSol.evaluation + 0.01 )
			{
				indiv = souspop->individus[j] ;
				souspop->individus[j] = souspop->individus[j+1] ;
				souspop->individus[j+1] = indiv ;
			}
		}
	}
}

Individu * Population::getIndividuBinT ()
{
	Individu * individu1 ;
	Individu * individu2 ;
	int place1, place2 ;

	// Picking the first individual in the merge of both subpopulations
	place1 = rand() % (valides->nbIndiv + invalides->nbIndiv) ;
	if ( place1 >= valides->nbIndiv ) 
		individu1 = invalides->individus[place1 - valides->nbIndiv] ;
	else 
		individu1 = valides->individus[place1] ;

	// Picking the second individual in the merge of both subpopulations
	place2 = rand() % (valides->nbIndiv + invalides->nbIndiv) ;
	if ( place2 >= valides->nbIndiv ) 
		individu2 = invalides->individus[place2 - valides->nbIndiv] ;
	else 
		individu2 = valides->individus[place2] ;

	evalExtFit(valides);
	evalExtFit(invalides);

	// Keeping the best one
	if (individu1->fitnessEtendu < individu2->fitnessEtendu)
		return individu1 ;
	else
		return individu2 ;
}

Individu * Population::getIndividuPourc (int pourcentage)
{
	int place ;
	// Picking the individual in the 25% best of the valide population, if there are individuals in this set
	if ((valides->nbIndiv*pourcentage)/100 != 0)
	{
		place = rand() % ((valides->nbIndiv*pourcentage)/100);
		return valides->individus[place] ;
	}
	// Picking the individual in the 25% best of the invalide population, if there are individuals in this set
	else if ((invalides->nbIndiv*pourcentage)/100 != 0)
	{
		place = rand() % ((invalides->nbIndiv*pourcentage)/100);
		return invalides->individus[place] ;
	}
	else // If everything fails
	{
		throw string ("ERROR SELECTION POURC") ;
		return NULL ;
	}
}

Individu * Population::getIndividuBestValide ()
{
	if (valides->nbIndiv != 0) return valides->individus[0] ;
	else return NULL ;
}

Individu * Population::getIndividuBestInvalide ()
{
	if (invalides->nbIndiv != 0) return invalides->individus[0] ;
	else return NULL ;
}

void Population::ExportBest (string nomFichier) 
{
	vector <int> rout ;
	vector < vector < vector <int> > > allRoutes ; 
	vector < vector < vector <int> > > allRoutesNodes ; 
	allRoutes.push_back(vector < vector <int> > ());
	allRoutesNodes.push_back(vector < vector <int> > ()) ;
	int compteur ;
	Noeud * noeudActuel ;
	LocalSearch * loc ;
	ofstream myfile;
	double temp, temp2 ;
	Individu * bestValide = getIndividuBestValide ();

	if (bestValide != NULL)
	{
		// we load the local search structure to have the full information on the routes and easily print the solution
		// we set a high penalty, so Split and LS does not have the bad idea to create an infeasible solution from the best known feasible one
		temp = params->penalityCapa ;
		temp2 = params->penalityLength ;
		params->penalityCapa = 100000 ;
		params->penalityLength = 100000 ;
		education(bestValide);
		loc = trainer->localSearch ;
		params->penalityCapa = temp ;
		params->penalityLength = temp2 ;

		// Little debugging tests before printing
		trainer->testPatternCorrectness();
		if (!trainer->estValide || trainer->coutSol.lengthViol > 0.000001 || trainer->coutSol.capacityViol > 0.000001)
			throw string("ERROR: Last individual became infeasible !!!!") ;
		
		// Opening the file to write the solution
		myfile.open(nomFichier.data());
		myfile.precision(10);
		cout.precision(10);
		
		// Writing the distance
    cout << "Writing the best solution : distance : " << trainer->coutSol.distance ;
    myfile << trainer->coutSol.distance << endl ;

		// Writing the number of routes
		if (params->periodique)
		{
			cout << " | nbRoutes : " << params->nbVehiculesPerDep ;
			myfile << params->nbVehiculesPerDep << endl ;
		}
		else
		{
			cout << " | nbRoutes : " << trainer->nbRoutes ;
			myfile << trainer->nbRoutes << endl ;
		}

		cout << " | in " << nomFichier.c_str() << endl ;

		// Printing the total time of the run
		myfile << std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now()-params->debut_time).count()/1.0e9 << endl ;

		// Printing the time to find the best solution
		myfile << timeBest << endl ;

		// Printing the routes and their content
		for (int k=1 ; k <= params->nbDays ; k++)
		{
			compteur = 1 ;
			allRoutes.push_back(vector < vector <int> > ());
			allRoutesNodes.push_back(vector < vector <int> > ()) ;
			for (int i=0 ; i < params->nombreVehicules[k] ; i++)
			{	
				// Test if the route is empty
				if (!loc->routes[k][i].depot->suiv->estUnDepot)
				{
					// The route is not empty
					// First, we pre-process again the data structures on the route with the flag "true", which allow to track back the visits
					loc->routes[k][i].updateRouteData(true); 
					noeudActuel = loc->routes[k][i].depot->suiv ;
					rout.clear();
					rout.push_back(loc->routes[k][i].depot->cour);
					rout.push_back(noeudActuel->cour);

					while (!noeudActuel->estUnDepot)
					{
						noeudActuel = noeudActuel->suiv ;
						rout.push_back(noeudActuel->cour);
					}

					allRoutes[k].push_back(rout);
					allRoutesNodes[k].push_back(loc->routes[k][i].depot->pred->seq0_i->bestCostNodes[0][0]) ;

					if( loc->routes[k][i].depot->pred->seq0_i->bestCostNodes[0][0].size() != rout.size())
						throw string ("Issue : mismatch between the route size and the number of arcs reported by the SeqData");

					myfile << " " << loc->routes[k][i].depot->cour ; // Printing the depot
					myfile << " " << (k-1)%params->ancienNbDays + 1 ; // Printing the day
					myfile << " " << compteur ; // Printing the index of the route
					myfile << " " << loc->routes[k][i].depot->pred->seq0_i->load ; // Printing the total demand
					myfile << " " << loc->routes[k][i].depot->pred->seq0_i->evaluation(loc->routes[k][i].depot->pred->seq0_i,loc->routes[k][i].vehicle) << " " ; // Printing the total cost of this route
					
					myfile << " " << (int)rout.size() ; // Printing the number of customers in the route
					for (int j=0 ; j < (int)rout.size() ; j++ ) // Printing the visits 
					{
						if (rout[j] < params->nbDepots)
							myfile << " (D " ;
						else
							myfile << " (S " ;
						myfile << rout[j] << "," ;
						myfile << loc->routes[k][i].depot->pred->seq0_i->bestCostNodes[0][0][j] << ")" ;
					}
					myfile << endl ;
					compteur ++ ;
				}
			}
		}

		myfile.close();

		// Check the solution
		if (!solutionChecker(allRoutes,allRoutesNodes,trainer->coutSol.distance,bestValide->maxRoute))
		{
			// If the solution does not pass the checker, then we erase the file (we will detect when running the script that some results are missing)
			for (int i=0 ; i < 10 ; i++)
				cout << "INFEASIBLE SOLUTION IN CHECKER -- ERASING SOLUTION !!!" << endl;
			myfile.open(nomFichier.data(), std::ofstream::trunc);
			myfile << "" << endl ;
			myfile.close();
		}

	}
	else
	{
		cout << "Impossible to find a feasible individual" << endl;
	}
}

bool Population::solutionChecker(vector < vector < vector < int > > > & allRoutes, vector < vector < vector <int> > > & allRoutesNodes, double expectedCost, double expectedMaxRoute)
{
	double totalCost = 0 ;
	double routeCost ;
	double maxRouteLength = 0 ;
	double totalLoad ;
	int cour ;

	// Verify that all customers are serviced
	// For the PCARP, it will also compute the patterns of the deliveries and verify that its correct.
	// This is done in a first step.
	vector <int> currentPatterns = vector <int> (params->nbDepots + params->nbClients) ;
	for (int d=1 ; d <= params->nbDays ; d++)
	{
		for (int r=0 ; r < (int)allRoutes[d].size() ; r++)
		{
			for (int i=1 ; i < (int)allRoutes[d][r].size() - 1; i++ )
			{
				currentPatterns[allRoutes[d][r][i]] += (int)pow(2.0,params->nbDays-d);
			}
		}
	}

	bool existsOneFeasiblePattern ;
	for (int i = params->nbDepots ; i < params->nbDepots + params->nbClients ; i++)
	{
		existsOneFeasiblePattern = false ;
		for (int p=0 ; p < (int)params->cli[i].visits.size() ; p++)
		{
			if (params->cli[i].visits[p].pat == currentPatterns[i]) {
				existsOneFeasiblePattern = true ;
      }
		}
		if (!existsOneFeasiblePattern)
		{
			cout << "SOLUTION CHECKER: Infeasible pattern" << endl ;
			return false ;
		}
	}

	// Verification of the load constraints
	for (int d=1 ; d <= params->nbDays ; d++)
	{
		for (int r=0 ; r < (int)allRoutes[d].size() ; r++)
		{
			// For each route
			if (allRoutes[d][r][0] >= params->nbDepots)
			{
				cout << "SOLUTION CHECKER: No depot at beginning of route" << endl ;
				return false ;
			}

			if (allRoutes[d][r][allRoutes[d][r].size()-1] >= params->nbDepots)
			{
				cout << "SOLUTION CHECKER: No depot at end of route" << endl ;
				return false ;
			}

			totalLoad = 0 ;
			for (int i=0 ; i < (int)allRoutes[d][r].size(); i++ )
			{
				cour = allRoutes[d][r][i] ;
        totalLoad += params->cli[cour].demandPatDay[currentPatterns[cour]][d] ;
			}
			if (totalLoad < 0)
			{
				cout << "SOLUTION CHECKER: Issue with the load" << endl ;
				return false ;
			}

			else if (totalLoad > params->ordreVehicules[d][r].vehicleCapacity + 0.0001)
			{
				cout << "SOLUTION CHECKER: Violation of load constraint" << endl ;
				return false ;
			}
		}
	}

	// Verification of the solution cost
	for (int d=1 ; d <= params->nbDays ; d++)
	{
		for (int r=0 ; r < (int)allRoutes[d].size() ; r++)
		{
			// For each route, sum the distances
			routeCost = 0 ;
			
      for (int i=0 ; i < (int)allRoutesNodes[d][r].size()-1; i++ )
      {
        int node_idx1 = allRoutesNodes[d][r][i];
        int node_idx2 = allRoutesNodes[d][r][i + 1];
        routeCost += params->cost_mat[node_idx1][node_idx2] ;
      }
			if (routeCost > maxRouteLength) // Updating the maximum route cost
				maxRouteLength = routeCost ;
			totalCost += routeCost ; // Summing the costs
		}
	}

	if (totalCost != expectedCost)
	{
		cout << "SOLUTION CHECKER: Cost is not correct" << endl ;
		return false ;
	}

	return true ; // Success
}

void Population::ExportBKS (string nomFichier) 
{
	double fit ;
	int secondValue ; 
	ifstream fichier ;

	fichier.open(nomFichier.c_str());
	if (fichier.is_open())
	{
		fichier >> fit ;
		fichier >> secondValue ;
		fichier.close();
		
		// Testing if the best solution is better than the BKS
		if (getIndividuBestValide () != NULL && getIndividuBestValide()->coutSol.evaluation < fit - 0.001)
		{
			cout << "!!! New BKS !!! : distance = " << getIndividuBestValide()->coutSol.evaluation << " " <<  endl ;
			ExportBest (nomFichier);
		}
	}
	else 
	{
		cout << " No best known solution (BKS) file has been found, creating a new file " << endl ;
		ExportBest (nomFichier);
	}
}

double Population::fractionValidesCharge ()
{ 
	int count = 0 ;
	for ( list<bool>::iterator it = listeValiditeCharge.begin(); it != listeValiditeCharge.end(); ++it )
		if (*it == true) count ++ ;

	return double(count)/50. ;
}

double Population::fractionValidesTemps ()
{ 
	int count = 0 ;
	for ( list<bool>::iterator it = listeValiditeTemps.begin(); it != listeValiditeTemps.end(); ++it )
		if (*it == true) count ++ ;

	return double(count)/50. ;
}

double Population::getDiversity(SousPop * pop)
{
	double total = 0 ;
	int count = 0 ;
	for ( int i=0 ; i < min(pop->nbIndiv,params->mu) ; i++ )
	{
		for (int j=i+1 ; j < min(pop->nbIndiv,params->mu) ; j++ )
		{
			total += pop->individus[i]->distance(pop->individus[j]);
			count ++ ;
		}
	}
	return total / (double)count ;
} 

double Population::getMoyenneValides ()
{
	double moyenne = 0 ;
	for (int i=0 ; i < min(valides->nbIndiv,params->mu) ; i ++)
		moyenne += valides->individus[i]->coutSol.evaluation ;
	return  moyenne / min(valides->nbIndiv,params->mu) ;
}

double Population::getMoyenneInvalides ()
{
	double moyenne = 0 ;
	for (int i=0 ; i <  min(invalides->nbIndiv,params->mu); i ++)
		moyenne += invalides->individus[i]->coutSol.evaluation ;
	return  moyenne / min(invalides->nbIndiv,params->mu) ;
}

double Population::getAgeValides ()
{
	double ageMoyen = 0 ;
	for (int i=0 ; i < min(valides->nbIndiv,params->mu) ; i ++)
		ageMoyen += valides->individus[i]->age ;
	return  ageMoyen / min(valides->nbIndiv,params->mu) ;
}

int Population::selectCompromis (SousPop * souspop)
{
	// Selects one individual to be eliminated from the population
	vector <int> classement ;
	int temp ;

	updateAge ();
	evalExtFit(souspop);

	for (int i=0 ; i < souspop->nbIndiv ; i++)
		classement.push_back(i);

	// Adding a penalty in case of clone (in the objective space or solution space)
	for (int i=1 ; i < souspop->nbIndiv ; i++)
	{
		if (souspop->individus[i]->distPlusProche(1) <= 0.001 ) // in solution space
			souspop->individus[i]->fitnessEtendu += 5 ;
		if (fitExist(souspop,souspop->individus[i])) // in objective space
			souspop->individus[i]->fitnessEtendu += 5 ;	
	}

	// Ranking the elements per extended fitness and selecting out the worst
	for (int n = 0 ; n < souspop->nbIndiv ; n++ )
	{
		for (int i = 0 ; i < souspop->nbIndiv - n - 1 ; i++ )
		{
			if ( souspop->individus[classement[i]]->fitnessEtendu > souspop->individus[classement[i+1]]->fitnessEtendu )
			{
				temp = classement[i+1] ;
				classement[i+1] = classement[i] ;
				classement[i] = temp ;
			}
		}
	}

	return classement.back();
}

void Population::updateAge ()
{
	for (int i=0 ; i < valides->nbIndiv ; i++)
		valides->individus[i]->age ++  ;

	for (int i=0 ; i < invalides->nbIndiv ; i++)
		invalides->individus[i]->age ++  ;
}

void Population::education(Individu * indiv)
{	
	indiv->recopieIndividu(trainer,indiv);
	trainer->generalSplit();
	trainer->updateLS();
	trainer->localSearch->runSearchTotal();
	trainer->updateIndiv();
	indiv->recopieIndividu(indiv,trainer);
}

void Population::prepare_to_get_solution(Individu * indiv)
{	
	indiv->recopieIndividu(trainer,indiv);
	if (trainer->hasInitialRouteBoundaries)
	{
		// Rerunning Split could change the route boundaries supplied by the caller.
    // Thus, don't rerun it and just use original route boundaries
		trainer->updateLS();
		return;
	}
	trainer->generalSplit();
	trainer->updateLS();
	trainer->updateIndiv();
	indiv->recopieIndividu(indiv,trainer);
}

void Population::prepare_stored_solution(const Individu * indiv)
{
	trainer->recopieIndividu(trainer, indiv);
	trainer->updateLS();
}

void Population::updateNbValides (Individu * indiv)
{		
	listeValiditeCharge.push_back(indiv->coutSol.capacityViol < 0.001);
	listeValiditeCharge.pop_front();
	listeValiditeTemps.push_back(indiv->coutSol.lengthViol < 0.001);
	listeValiditeTemps.pop_front();
}

void Population::afficheEtat(int nbIter)
{
	// Some traces to observe the status of the population
	cout.precision(8);

	cout << "It " << nbIter << " | Sol " ;

	if (getIndividuBestValide () != NULL)
		cout << getIndividuBestValide()->coutSol.distance << " " << getIndividuBestValide()->coutSol.routes << " "  ;
	else
		cout << "NO-VALID " ;

	if (getIndividuBestInvalide () != NULL)
		cout << getIndividuBestInvalide()->coutSol.evaluation ;
	else
		cout << "NO-INVALID" ;

	cout << " | Moy " << getMoyenneValides() << " " << getMoyenneInvalides()
		<< " | Div " << getDiversity(valides) << " " << getDiversity(invalides) << endl
		<< " | Val " << fractionValidesCharge() << " " << fractionValidesTemps()
		<< " | Pen " << params->penalityCapa << " " << params->penalityLength
		<< " | Pop " << valides->nbIndiv << " " << invalides->nbIndiv ;
	if (getIndividuBestInvalide() != NULL && getIndividuBestValide() == NULL)
		cout << " | Feas : distance " << getIndividuBestInvalide()->coutSol.distance
		<< " duration " << getIndividuBestInvalide()->coutSol.lengthViol 
		<< " load " << getIndividuBestInvalide()->coutSol.capacityViol ;
	cout << endl ;
	//cout << " | Age Valides : " << getAgeValides() << endl ;
}
