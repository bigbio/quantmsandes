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

def sdrfsOf(String path) {
    def (projects, files) = Sdrfs.read(file(path))
    return [projects, files.collect { f -> f.toString() }]
}
