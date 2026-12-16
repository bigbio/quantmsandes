def planUnits(String path) {
    return Plan.units(file(path))
}

def planRuns(String path) {
    return Plan.runs(file(path))
}
