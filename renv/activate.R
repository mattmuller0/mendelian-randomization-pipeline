
local({

  # the requested version of renv
  version <- "1.0.7"
  attr(version, "sha") <- NULL

  # the project directory
  project <- getwd()

  # use start-up diagnostics if enabled
  diagnostics <- Sys.getenv("RENV_STARTUP_DIAGNOSTICS", unset = "FALSE")
  if (diagnostics) {
    start <- Sys.time()
    prefix <- "[renv startup diagnostics]"
    options(renv.startup.diagnostics = TRUE)
  }

  # signal that we're loading renv during R startup
  Sys.setenv("RENV_R_INITIALIZING" = "true")
  on.exit(Sys.unsetenv("RENV_R_INITIALIZING"), add = TRUE)

  # signal that we've consented to use renv
  options(renv.consent = TRUE)

  # load the 'utils' package eagerly -- this ensures that renv shims, which
  # mask 'utils' packages, parsing code that attempts to access the system
  # version of 'utils' won't fail
  library(utils, lib.loc = .Library)

  # unload renv if it's already been loaded
  if ("renv" %in% loadedNamespaces())
    unloadNamespace("renv")

  # load bootstrap tools
  `%||%` <- function(x, y) {
    if (is.null(x)) y else x
  }

  catf <- function(fmt, ..., appendLF = TRUE) {

    quiet <- getOption("renv.bootstrap.quiet", default = FALSE)
    if (quiet)
      return(invisible())

    msg <- sprintf(fmt, ...)
    cat(msg, file = stdout(), sep = if (appendLF) "\n" else "")

    invisible(msg)

  }

  header <- function(label,
                     ...,
                     prefix = "#",
                     suffix = "-",
                     n = min(getOption("width"), 78))
  {
    label <- sprintf(label, ...)
    n <- max(n - nchar(label) - nchar(prefix) - 2L, 8L)
    if (n <= 0)
      return(paste(prefix, label))

    tail <- paste(rep.int(suffix, n), collapse = "")
    paste0(prefix, " ", label, " ", tail)

  }

  startswith <- function(string, prefix) {
    substring(string, 1, nchar(prefix)) == prefix
  }

  bootstrap <- function(version, library) {

    # attempt to download renv
    catf(header("Downloading renv %s", version))
    tarball <- tryCatch(renv_bootstrap_download(version), error = identity)
    if (inherits(tarball, "error"))
      stop("failed to download renv ", version)

    # now attempt to install
    catf(header("Installing renv %s", version))
    status <- tryCatch(renv_bootstrap_install(version, tarball, library), error = identity)
    if (inherits(status, "error"))
      stop("failed to install renv ", version)

  }

  renv_bootstrap_tests_running <- function() {
    getOption("renv.tests.running", default = FALSE)
  }

  renv_bootstrap_repos <- function() {

    # get CRAN repository
    cran <- getOption("renv.repos.cran", "https://cloud.r-project.org")

    # check for repos override
    repos <- Sys.getenv("RENV_CONFIG_REPOS_OVERRIDE", unset = NA)
    if (!is.na(repos)) {

      # check for NULL entry
      if (repos == "NULL")
        return(character())

      # otherwise, make a named vector
      repos <- strsplit(repos, "\\s*,\\s*")[[1]]
      keys <- vapply(repos, function(repo) {
        idx <- regexpr("=", repo, fixed = TRUE)
        if (idx == -1L)
          return("")
        substring(repo, 1L, idx - 1L)
      }, FUN.VALUE = character(1))

      vals <- vapply(repos, function(repo) {
        idx <- regexpr("=", repo, fixed = TRUE)
        if (idx == -1L)
          return(repo)
        substring(repo, idx + 1L)
      }, FUN.VALUE = character(1))

      repos <- setNames(vals, keys)
      repos[repos == "CRAN"] <- cran
      return(repos)

    }

    # check for lockfile repositories
    repos <- tryCatch(renv_bootstrap_repos_lockfile(), error = identity)
    if (!inherits(repos, "error") && length(repos))
      return(repos)

    # retrieve current repos
    repos <- getOption("repos")

    # ensure @CRAN@ entries are resolved
    repos[repos == "@CRAN@"] <- cran

    # add in renv.bootstrap.repos
    default <- c(CRAN = cran)
    extra <- getOption("renv.bootstrap.repos", default = default)
    repos <- c(repos, extra)

    # remove duplicates that might've entered
    dupes <- duplicated(repos) | duplicated(names(repos))
    repos[!dupes]

  }

  renv_bootstrap_repos_lockfile <- function() {

    lockpath <- Sys.getenv("RENV_PATHS_LOCKFILE", unset = "renv.lock")
    if (!file.exists(lockpath))
      return(NULL)

    lockfile <- tryCatch(renv_json_read(lockpath), error = identity)
    if (inherits(lockfile, "error")) {
      warning(lockfile)
      return(NULL)
    }

    repos <- lockfile$R$Repositories
    if (length(repos) == 0)
      return(NULL)

    keys <- vapply(repos, `[[`, "Name", FUN.VALUE = character(1))
    vals <- vapply(repos, `[[`, "URL", FUN.VALUE = character(1))
    names(vals) <- keys

    return(vals)

  }

  renv_bootstrap_download <- function(version) {

    sha <- attr(version, "sha", exact = TRUE)

    methods <- if (!is.null(sha)) {

      # attempt to download from github
      list(
        renv_bootstrap_download_github
      )

    } else {

      # attempt to download from CRAN
      list(
        renv_bootstrap_download_cran_latest,
        renv_bootstrap_download_cran_archive
      )

    }

    for (method in methods) {
      path <- tryCatch(method(version), error = identity)
      if (is.character(path) && file.exists(path))
        return(path)
    }

    stop("failed to download renv ", version)

  }

  renv_bootstrap_download_cran_latest <- function(version) {

    spec <- renv_bootstrap_download_cran_latest_find(version)
    type  <- spec$type
    repos <- spec$repos

    baseurl <- utils::contrib.url(repos = repos, type = type)
    ext <- if (type == "source") ".tar.gz" else ".tgz"
    name <- sprintf("renv_%s%s", version, ext)
    url <- paste(baseurl, name, sep = "/")

    destfile <- file.path(tempdir(), name)
    status <- tryCatch(
      renv_bootstrap_download_impl(url, destfile),
      condition = identity
    )

    if (inherits(status, "condition"))
      return(FALSE)

    # report success and return
    destfile

  }

  renv_bootstrap_download_cran_latest_find <- function(version) {

    # check whether binaries are supported on this system
    binary <-
      getOption("renv.bootstrap.binary", default = TRUE) &&
      !identical(.Platform$pkgType, "source") &&
      !identical(getOption("pkgType"), "source") &&
      Sys.info()[["sysname"]] %in% c("Darwin", "Windows")

    types <- c(if (binary) "binary", "source")

    for (type in types) {

      repos <- renv_bootstrap_download_cran_latest_repos(version, type)
      if (length(repos))
        return(list(repos = repos, type = type))

    }

    stop("failed to find renv ", version, " in any repositories")

  }

  renv_bootstrap_download_cran_latest_repos <- function(version, type) {

    repos <- renv_bootstrap_repos()

    for (repo in repos) {

      # retrieve package database for this repository
      db <- tryCatch(
        as.data.frame(
          utils::available.packages(type = type, repos = repo),
          stringsAsFactors = FALSE
        ),
        error = identity
      )

      if (inherits(db, "error"))
        next

      entry <- db[db$Package == "renv", ]
      if (nrow(entry) == 0L)
        next

      if (!identical(entry$Version, version))
        next

      return(repo)

    }

    return(character())

  }

  renv_bootstrap_download_cran_archive <- function(version) {

    name <- sprintf("renv_%s.tar.gz", version)
    repos <- renv_bootstrap_repos()
    urls <- file.path(repos, "src/contrib/Archive/renv", name)
    destfile <- file.path(tempdir(), name)

    for (url in urls) {

      status <- tryCatch(
        renv_bootstrap_download_impl(url, destfile),
        condition = identity
      )

      if (identical(status, 0L))
        return(destfile)

    }

    stop("failed to find renv ", version, " in any repositories")

  }

  renv_bootstrap_download_github <- function(version) {

    enabled <- Sys.getenv("RENV_BOOTSTRAP_FROM_GITHUB", unset = "TRUE")
    if (!identical(enabled, "TRUE"))
      return(FALSE)

    sha <- attr(version, "sha", exact = TRUE)
    url <- if (is.null(sha)) {
      fmt <- "https://api.github.com/repos/rstudio/renv/tarball/v%s"
      sprintf(fmt, version)
    } else {
      fmt <- "https://api.github.com/repos/rstudio/renv/tarball/%s"
      sprintf(fmt, sha)
    }

    name <- sprintf("renv_%s.tar.gz", version %||% sha)
    destfile <- file.path(tempdir(), name)

    status <- tryCatch(
      renv_bootstrap_download_impl(url, destfile),
      condition = identity
    )

    if (!identical(status, 0L))
      return(FALSE)

    renv_bootstrap_download_augment(destfile)

    return(destfile)

  }

  renv_bootstrap_download_augment <- function(destfile) {

    sha <- attr(version, "sha", exact = TRUE)
    if (is.null(sha))
      return(destfile)

    # augment the description
    descpath <- file.path(tempdir(), "DESCRIPTION")
    on.exit(unlink(descpath), add = TRUE)
    utils::untar(destfile, files = "DESCRIPTION", exdir = tempdir())
    desc <- readLines(descpath)

    # update the version
    if (!is.null(sha)) {
      renvver <- sprintf("renv-%s", sha)
      remotesha <- sprintf("RemoteSha: %s", sha)
      pattern <- "^Version:\\s*"
      replacement <- sprintf("Version: %s\nRemoteType: github\nRemoteHost: api.github.com\nRemoteRepo: renv\nRemoteUsername: rstudio\nRemoteRef: %s\n%s", renvver, sha, remotesha)
      desc <- gsub(pattern, replacement, desc)
    }

    # re-pack with the updated description
    writeLines(desc, con = descpath)
    base <- basename(destfile)
    base <- substring(base, 1L, nchar(base) - nchar(".tar.gz"))
    args <- c("-czf", destfile, "-C", dirname(descpath), "--transform", sprintf("s,DESCRIPTION,%s/DESCRIPTION,", base), "DESCRIPTION")
    system2(tar(), args)

    invisible(destfile)

  }

  renv_bootstrap_download_impl <- function(url, destfile) {

    mode <- "wb"

    # https://bugs.r-project.org/show_bug.cgi?id=18715
    auth <- renv_bootstrap_download_auth(url)
    headers <- renv_bootstrap_download_custom_headers(url)
    if (nzchar(auth) || length(headers)) {

      fields <- c(
        if (nzchar(auth)) paste("Authorization:", auth),
        if (length(headers)) headers
      )

      curl <- Sys.which("curl")
      if (!nzchar(curl))
        stop("'curl' is required for downloads with custom headers")

      args <- c(
        "--silent", "--show-error",
        "--location", "--fail",
        "-H", shQuote(fields),
        "--output", shQuote(destfile),
        url
      )

      return(system2(curl, args))

    } else if (capabilities("libcurl")) {
      return(renv_bootstrap_download_libcurl(url, destfile, mode))
    }

    utils::download.file(
      url      = url,
      destfile = destfile,
      mode     = mode,
      quiet    = TRUE
    )

  }

  renv_bootstrap_download_libcurl <- function(url, destfile, mode = "wb") {

    # attempt to download
    status <- tryCatch(
      suppressWarnings(utils::download.file(
        url      = url,
        destfile = destfile,
        method   = "libcurl",
        mode     = mode,
        quiet    = TRUE
      )),
      error = identity
    )

    # report errors
    if (inherits(status, "error"))
      return(1L)

    status

  }

  renv_bootstrap_download_auth_type <- function() {
    Sys.getenv("RENV_BOOTSTRAP_AUTH_TYPE", unset = "github-token")
  }

  renv_bootstrap_download_auth <- function(url) {

    authtype <- renv_bootstrap_download_auth_type()
    if (!nzchar(authtype))
      return("")

    if (!grepl("api.github.com", url, fixed = TRUE))
      return("")

    switch(
      authtype,
      "github-token" = renv_bootstrap_download_auth_github(),
      ""
    )

  }

  renv_bootstrap_download_auth_github <- function() {

    for (envvar in c("GITHUB_TOKEN", "GITHUB_PAT", "GH_TOKEN")) {
      pat <- Sys.getenv(envvar, unset = NA)
      if (!is.na(pat))
        return(paste("token", pat))
    }

    ""

  }

  renv_bootstrap_download_custom_headers <- function(url) {
    headers <- getOption("renv.download.headers")
    if (is.null(headers))
      return(character())
    if (!is.function(headers))
      return(character())
    headers(url)
  }

  renv_bootstrap_install <- function(version, tarball, library) {

    # attempt to install
    dir.create(library, showWarnings = FALSE, recursive = TRUE)
    output <- install.packages(
      pkgs     = tarball,
      lib      = library,
      type     = "source",
      quiet    = TRUE,
      verbose  = FALSE
    )

    # check for successful install
    ok <- "renv" %in% list.files(library)
    if (!ok)
      stop("failed to install renv ", version)

    # move sources into install directory
    source <- file.path(library, "renv/tar")
    target <- file.path(library, "renv/tar", version)
    dir.create(target, showWarnings = FALSE, recursive = TRUE)
    file.copy(tarball, target)

  }

  renv_bootstrap_platform_prefix <- function() {

    # construct version prefix
    version <- paste(R.version$major, R.version$minor, sep = ".")
    prefix <- paste("R", numeric_version(version)[1, 1:2], sep = "-")

    # include the OS on Linux
    os <- .Platform$OS.type
    if (os == "unix") {

      # read operating system info
      info <- Sys.info()
      sysname <- info[["sysname"]]

      # normalize
      if (sysname == "Darwin")
        return(paste(prefix, "macos", sep = "/"))

      # append id to the prefix
      release <- tryCatch(
        renv_bootstrap_platform_prefix_linux(),
        error = identity
      )

      if (!inherits(release, "error") && length(release) == 1)
        prefix <- paste(prefix, release, sep = "/")

    }

    prefix

  }

  renv_bootstrap_platform_prefix_linux <- function() {

    # read os-release
    os <- file.path("/etc/os-release")
    if (!file.exists(os))
      return(NULL)

    # parse it
    contents <- readLines(os)
    hasname <- grepl("^ID=", contents)
    hasversion <- grepl("^VERSION_ID=", contents)

    if (!any(hasname) || !any(hasversion))
      return(NULL)

    name <- gsub("^ID=\\s*|\"", "", contents[hasname][1])
    version <- gsub("^VERSION_ID=\\s*|\"", "", contents[hasversion][1])
    version <- gsub("\\..*", "", version)

    paste(name, version, sep = "-")

  }

  renv_bootstrap_library_root_name <- function(project) {

    # use project name as-is if requested
    asis <- Sys.getenv("RENV_PATHS_LIBRARY_ROOT_ASIS", unset = "FALSE")
    if (asis)
      return(basename(project))

    # otherwise, generate a unique name
    id <- substring(renv_bootstrap_hash_text(project), 1L, 8L)
    paste(basename(project), id, sep = "-")

  }

  renv_bootstrap_library_root <- function(project) {

    prefix <- renv_bootstrap_profile_prefix()

    path <- Sys.getenv("RENV_PATHS_LIBRARY", unset = NA)
    if (!is.na(path))
      return(paste(c(path, prefix), collapse = "/"))

    path <- renv_bootstrap_library_root_impl(project)
    if (!is.null(path))
      return(paste(c(path, prefix), collapse = "/"))

    renv_bootstrap_library_root_default(project)

  }

  renv_bootstrap_library_root_default <- function(project) {
    prefix <- renv_bootstrap_profile_prefix()
    paste(c(project, "renv/library", prefix), collapse = "/")
  }

  renv_bootstrap_library_root_impl <- function(project) {

    root <- Sys.getenv("RENV_PATHS_LIBRARY_ROOT", unset = NA)
    if (!is.na(root))
      return(paste(c(root, renv_bootstrap_library_root_name(project)), collapse = "/"))

    type <- renv_bootstrap_project_type(project)
    if (identical(type, "package")) {
      platform <- renv_bootstrap_platform_prefix()
      root <- Sys.getenv("RENV_PATHS_CACHE", unset = renv_bootstrap_paths_renv("cache"))
      return(file.path(root, "library", platform))
    }

  }

  renv_bootstrap_validate_version <- function(version, library = NULL) {

    # resolve library path
    library <- library %||% renv_bootstrap_library_root(project)

    # retrieve installed package info
    libpath <- file.path(library, "renv")
    desc <- suppressWarnings(read.dcf(file.path(libpath, "DESCRIPTION")))
    if (is.na(desc["Version"]))
      return(FALSE)

    # check that the expected version matches
    sha <- attr(version, "sha", exact = TRUE)
    if (is.null(sha)) {
      identical(desc[, "Version", drop = TRUE], version)
    } else {
      pattern <- sprintf("renv-%s", sha)
      grepl(pattern, desc[, "Version", drop = TRUE], fixed = TRUE)
    }

  }

  renv_bootstrap_hash_text <- function(text) {

    hashfile <- tempfile("renv-hash-")
    on.exit(unlink(hashfile), add = TRUE)

    writeLines(text, con = hashfile)
    tools::md5sum(hashfile)

  }

  renv_bootstrap_load <- function(project, library) {

    # load renv
    if (renv_bootstrap_load_impl(project, library))
      return(TRUE)

    # failed to load
    FALSE

  }

  renv_bootstrap_load_impl <- function(project, library) {

    # try loading with regular library path
    if (renv_bootstrap_load_impl_core(project, library))
      return(TRUE)

    # if that failed, try loading from user library
    userlib <- renv_bootstrap_user_library()
    if (renv_bootstrap_load_impl_core(project, userlib))
      return(TRUE)

    # failed to load
    FALSE

  }

  renv_bootstrap_load_impl_core <- function(project, library) {

    # don't run if the version of renv loaded isn't correct
    if (!renv_bootstrap_validate_version(version, library))
      return(FALSE)

    # try to load renv from the project library
    if (requireNamespace("renv", lib.loc = library, quietly = TRUE)) {

      # set the library path
      .libPaths(c(library, .libPaths()))

      # run our load hooks
      renv_bootstrap_load_hook(project)

      # silence some warnings that might arise
      # https://github.com/rstudio/renv/issues/1672
      # https://github.com/rstudio/renv/issues/1687
      options(renv.settings.synchronized = TRUE)
      options(renv.config.synchronized.check = FALSE)
      options(renv.config.pak.enabled = FALSE)

      # register renv load finish hook
      reg.finalizer(
        e = .GlobalEnv,
        f = function(e) renv_bootstrap_load_finish(project),
        onexit = TRUE
      )

      # call renv load
      renv::load(project = project)

      # done
      return(TRUE)

    }

    FALSE

  }

  renv_bootstrap_load_hook <- function(project) {

    # check for any load hooks
    pattern <- "^\\s*#\\s*renv::load::begin\\s*$"
    profile <- file.path(project, ".Rprofile")
    if (!file.exists(profile))
      return()

    contents <- readLines(profile, warn = FALSE)
    idx <- grep(pattern, contents, perl = TRUE)
    if (length(idx) != 1L)
      return()

    source(profile, local = FALSE, echo = FALSE)

  }

  renv_bootstrap_load_finish <- function(project) {

    # check for any load hooks
    pattern <- "^\\s*#\\s*renv::load::finish\\s*$"
    profile <- file.path(project, ".Rprofile")
    if (!file.exists(profile))
      return()

    contents <- readLines(profile, warn = FALSE)
    idx <- grep(pattern, contents, perl = TRUE)
    if (length(idx) != 1L)
      return()

    source(profile, local = FALSE, echo = FALSE)

  }

  renv_bootstrap_profile_prefix <- function() {

    profile <- renv_bootstrap_profile()
    if (is.null(profile))
      return(NULL)

    paste("profiles", profile, "renv", sep = "/")

  }

  renv_bootstrap_profile <- function() {

    profile <- Sys.getenv("RENV_PROFILE", unset = NA)
    if (!is.na(profile) && nzchar(profile))
      return(profile)

    profile <- Sys.getenv("RENV_DEFAULT_PROFILE", unset = "")
    if (nzchar(profile))
      return(profile)

  }

  renv_bootstrap_path_absolute <- function(path) {

    substr(path, 1, 1) %in% c("~", "/", "\\") || (
      substr(path, 1, 1) %in% c(letters, LETTERS) &&
        substr(path, 2, 3) %in% c(":/", ":\\")
    )

  }

  renv_bootstrap_paths_renv <- function(..., temp = FALSE) {

    # compute renv root from environment
    root <- Sys.getenv("RENV_PATHS_ROOT", unset = NA)
    if (!is.na(root))
      return(file.path(root, ...))

    # check for XDG directories
    envvars <- c(
      if (temp) "XDG_RUNTIME_DIR",
      "XDG_DATA_HOME"
    )

    for (envvar in envvars) {
      root <- Sys.getenv(envvar, unset = NA)
      if (!is.na(root))
        return(file.path(root, "renv", ...))
    }

    # fallback to default location
    sysname <- Sys.info()[["sysname"]]
    if (sysname == "Windows")
      file.path(Sys.getenv("LOCALAPPDATA"), "renv", ...)
    else if (sysname == "Darwin")
      file.path("~/Library/Application Support/renv", ...)
    else
      file.path("~/.local/share/renv", ...)

  }

  renv_bootstrap_project_type <- function(project) {

    descpath <- file.path(project, "DESCRIPTION")
    if (!file.exists(descpath))
      return("unknown")

    desc <- tryCatch(
      read.dcf(descpath, all = TRUE),
      error = identity
    )

    if (inherits(desc, "error"))
      return("unknown")

    type <- desc$Type
    if (!is.null(type))
      return(tolower(type))

    package <- desc$Package
    if (!is.null(package))
      return("package")

    "unknown"

  }

  renv_bootstrap_user_library <- function() {
    platform <- renv_bootstrap_platform_prefix()
    renv_bootstrap_paths_renv("library", platform)
  }

  renv_bootstrap_run <- function(project) {

    # read lockfile
    lockpath <- Sys.getenv("RENV_PATHS_LOCKFILE", unset = "renv.lock")
    if (!file.exists(lockpath))
      return(invisible())

    lockfile <- tryCatch(renv_json_read(lockpath), error = identity)
    if (inherits(lockfile, "error")) {
      warning(lockfile)
      return(invisible())
    }

    # find renv in the lockfile
    record <- lockfile$Packages$renv
    if (is.null(record)) {
      catf("* The lockfile does not contain an entry for 'renv'.")
      return(invisible())
    }

    # construct version string
    version <- record$Version
    if (is.null(version)) {
      catf("* Cannot install 'renv': no version recorded in the lockfile.")
      return(invisible())
    }

    sha <- record$RemoteSha
    attr(version, "sha") <- sha

    # construct library path
    library <- renv_bootstrap_library_root(project)

    # attempt to load
    if (renv_bootstrap_load(project, library))
      return(invisible())

    # load failed -- install
    catf(header("Installing renv [%s]", version))
    bootstrap(version, library)
    catf("* Successfully installed and loaded renv %s.", version)

    # reload now
    if (renv_bootstrap_load(project, library))
      return(invisible())

    # failed to load after install
    catf("* renv %s was installed, but could not be loaded.", version)
    invisible()

  }

  renv_json_read <- function(file = NULL, text = NULL) {

    jlerr <- NULL

    # prefer jsonlite if available
    if ("jsonlite" %in% loadedNamespaces())
      return(jsonlite::fromJSON(file, simplifyVector = FALSE))

    json <- tryCatch(renv_json_read_jsonlite(file, text), error = identity)
    if (!inherits(json, "error"))
      return(json)

    jlerr <- json

    json <- tryCatch(renv_json_read_default(file, text), error = identity)
    if (!inherits(json, "error"))
      return(json)

    if (!is.null(jlerr))
      stop(jlerr)
    else
      stop(json)

  }

  renv_json_read_jsonlite <- function(file = NULL, text = NULL) {
    jsonlite <- renv_json_require_jsonlite()
    jsonlite$fromJSON(txt = file %||% text, simplifyVector = FALSE)
  }

  renv_json_require_jsonlite <- function() {

    if (requireNamespace("jsonlite", quietly = TRUE))
      return(asNamespace("jsonlite"))

    ns <- tryCatch(
      loadNamespace("jsonlite", versionCheck = list(op = ">=", version = "1.6")),
      error = identity
    )

    if (inherits(ns, "error"))
      stop(ns)

    return(ns)

  }

  renv_json_read_default <- function(file = NULL, text = NULL) {

    # find strings in the JSON
    text <- paste(text %||% readLines(file, warn = FALSE), collapse = "\n")

    # find strings in the JSON
    pattern <- '["](?:(?:\\\\.)|(?:[^"\\\\]))*?["]'
    locs <- gregexpr(pattern, text, perl = TRUE)[[1]]

    # if any are found, replace them with placeholders
    replaced <- text
    strings <- character()
    replacements <- character()

    if (!identical(c(locs), -1L)) {

      # extract strings
      starts <- locs
      ends <- locs + attr(locs, "match.length") - 1L
      strings <- substring(text, starts, ends)

      # only528 keep  unique strings
      strings <- unique(strings)

      # compute JSON-safe replacements
      replacements <- sprintf('
"\032Column%i\032"', seq_along(strings))

      # replace each string
      for (i in seq_along(strings)) {
        old <- strings[[i]]
        new <- replacements[[i]]
        replaced <- gsub(old, new, replaced, fixed = TRUE)
      }

    }

    # transform the JSON into something the R parser can understand
    transformed <- replaced
    transformed <- gsub("{}", "`names<-`(list(), character())", transformed, fixed = TRUE)
    transformed <- gsub("[[{]", "list(", transformed, perl = TRUE)
    transformed <- gsub("[]}]", ")", transformed, perl = TRUE)
    transformed <- gsub(":", "=", transformed, fixed = TRUE)
    text <- paste(transformed, collapse = "\n")

    # parse it
    json <- parse(text = text, keep.source = FALSE, srcfile = NULL)[[1L]]

    # construct map between placeholders and original strings
    map <- as.character(strings)
    names(map) <- as.character(replacements)

    # convert to list
    renv_json_read_remap(json, map)

  }

  renv_json_read_remap <- function(json, map) {

    # fix NULL
    if (is.null(json))
      return(NULL)

    # fix TRUE, FALSE
    if (is.logical(json))
      return(json)

    # fix numeric
    if (is.numeric(json))
      return(json)

    # fix strings
    if (is.character(json)) {
      val <- map[[json]]
      if (!is.null(val))
        return(renv_json_read_remap_string(val))
      return(json)
    }

    # handle calls (list)
    if (is.call(json)) {
      json <- as.list(json)
      jn <- names(json)
      result <- lapply(json[-1L], renv_json_read_remap, map = map)
      names(result) <- renv_json_read_remap(jn[-1L], map = map)
      return(result)
    }

    # other type -- don't know what to do
    json

  }

  renv_json_read_remap_string <- function(val) {

    # repair unescaping done by the R parser
    val <- gsub("\005n", "\n", val, fixed = TRUE)
    val <- gsub("\005r", "\r", val, fixed = TRUE)
    val <- gsub("\005t", "\t", val, fixed = TRUE)
    val <- gsub("\005b", "\b", val, fixed = TRUE)
    val <- gsub("\005f", "\f", val, fixed = TRUE)

    # remove wrapping quotes
    n <- nchar(val)
    substring(val, 2, n - 1)

  }

  tar <- function() {
    tar <- Sys.getenv("TAR", unset = NA)
    if (is.na(tar)) "tar" else tar
  }

  # run bootstrap
  renv_bootstrap_run(project)

})
