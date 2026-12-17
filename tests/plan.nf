def planUnits(String path) {
    return Plan.units(file(path))
}

def checkGroups(String path) {
    Plan.checkGroups(file(path))
    return true
}

def planRuns(String path) {
    return Plan.runs(file(path))
}
