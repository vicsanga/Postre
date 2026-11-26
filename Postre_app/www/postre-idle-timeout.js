(function () {
  "use strict";

  var META_NAME = "postre-idle-timeout-ms";
  var STORAGE_PREFIX = "postre-idle:";
  var LAST_ACTIVITY_SUFFIX = ":last-activity";
  var STOP_REQUEST_SUFFIX = ":stop-requested";
  var STORAGE_WRITE_THROTTLE_MS = 2000;
  var STOP_RETRY_DELAYS_MS = [0, 1000, 2500];
  var STATUS_WAIT_LIMIT_MS = 30000;
  var MAX_TIMER_DELAY_MS = 2147483647;
  var IDLE_STOPPED_MESSAGE =
    "Your POSTRE session was closed due to inactivity. Click the button below to restart the app.";

  var enabled = false;
  var closing = false;
  var proxyId = null;
  var timeoutMs = null;
  var lastActivityKey = null;
  var stopRequestKey = null;
  var expiryTimer = null;
  var pendingStorageWriteTimer = null;
  var lastObservedActivity = 0;
  var lastStoredActivity = 0;

  function logWarning(message, error) {
    if (window.console && typeof window.console.warn === "function") {
      window.console.warn("[POSTRE idle timeout] " + message, error || "");
    }
  }

  function readTimeoutMs() {
    var meta = document.querySelector('meta[name="' + META_NAME + '"]');
    return Number(meta.getAttribute("content"));
  }

  function getProxyContext() {
    try {
      if (window.parent === window) {
        return null;
      }

      var parentWindow = window.parent;
      var parentShiny = parentWindow.Shiny;
      var proxy =
        parentShiny &&
        parentShiny.app &&
        parentShiny.app.runtimeState &&
        parentShiny.app.runtimeState.proxy;

      if (!proxy || typeof proxy.id !== "string" || proxy.id.length === 0) {
        return null;
      }

      return {
        id: proxy.id,
        parentWindow: parentWindow,
        shiny: parentShiny
      };
    } catch (error) {
      // A cross-origin or standalone parent means POSTRE is not in its
      // supported ShinyProxy iframe, so the idle timeout must remain disabled.
      return null;
    }
  }

  function storageIsAvailable() {
    var testKey = STORAGE_PREFIX + "storage-test";

    try {
      window.localStorage.setItem(testKey, "1");
      window.localStorage.removeItem(testKey);
      return true;
    } catch (error) {
      logWarning(
        "localStorage is unavailable; the timeout is disabled so one tab cannot stop an active tab.",
        error
      );
      return false;
    }
  }

  function readStoredTimestamp(key) {
    try {
      var value = Number(window.localStorage.getItem(key));
      return Number.isFinite(value) && value > 0 ? value : null;
    } catch (error) {
      disableTimeout("Could not read shared activity state.", error);
      return null;
    }
  }

  function writeStorage(key, value) {
    try {
      window.localStorage.setItem(key, String(value));
      return true;
    } catch (error) {
      disableTimeout("Could not write shared activity state.", error);
      return false;
    }
  }

  function disableTimeout(message, error) {
    enabled = false;
    window.clearTimeout(expiryTimer);
    window.clearTimeout(pendingStorageWriteTimer);
    expiryTimer = null;
    pendingStorageWriteTimer = null;
    logWarning(message + " The idle timeout has been disabled for this tab.", error);
  }

  function stopHasBeenRequested() {
    try {
      return window.localStorage.getItem(stopRequestKey) !== null;
    } catch (error) {
      disableTimeout("Could not read the shared stop state.", error);
      return false;
    }
  }

  function scheduleExpiry(activityTimestamp) {
    if (!enabled || closing) {
      return;
    }

    window.clearTimeout(expiryTimer);
    var remaining = Math.max(0, activityTimestamp + timeoutMs - Date.now());
    expiryTimer = window.setTimeout(
      checkForInactivity,
      Math.min(remaining, MAX_TIMER_DELAY_MS)
    );
  }

  function persistLatestActivity() {
    pendingStorageWriteTimer = null;

    if (!enabled || closing || stopHasBeenRequested()) {
      return;
    }

    if (writeStorage(lastActivityKey, lastObservedActivity)) {
      lastStoredActivity = lastObservedActivity;
      scheduleExpiry(lastObservedActivity);
    }
  }

  function recordActivity(event) {
    if (!enabled || closing || (event && event.isTrusted !== true)) {
      return;
    }

    if (stopHasBeenRequested()) {
      closeCoordinatedFrame();
      return;
    }

    var now = Date.now();
    lastObservedActivity = now;

    // Throttle both shared writes and timer rescheduling while retaining a
    // trailing update for the user's final interaction.
    if (now - lastStoredActivity >= STORAGE_WRITE_THROTTLE_MS) {
      window.clearTimeout(pendingStorageWriteTimer);
      pendingStorageWriteTimer = null;
      persistLatestActivity();
      return;
    }

    if (pendingStorageWriteTimer === null) {
      pendingStorageWriteTimer = window.setTimeout(
        persistLatestActivity,
        STORAGE_WRITE_THROTTLE_MS - (now - lastStoredActivity)
      );
    }
  }

  function markParentAsStopping(context) {
    try {
      context.shiny.app.runtimeState.appStopped = true;
      if (
        context.shiny.ui &&
        typeof context.shiny.ui.showStoppingPage === "function"
      ) {
        context.shiny.ui.showStoppingPage();
      }
    } catch (error) {
      logWarning("Could not show the native ShinyProxy stopping page.", error);
    }
  }

  function setIdleStoppedMessage(context) {
    var parentDocument = context.parentWindow.document;
    var messageContainer = parentDocument.querySelector(
      "#appStopped .loading-txt"
    );

    if (!messageContainer) {
      return;
    }

    // Preserve ShinyProxy's native restart control and replace only the
    // explanatory text for closures initiated by POSTRE's idle timeout.
    var restartControls = messageContainer.querySelector(".refreshButton");
    messageContainer.textContent = IDLE_STOPPED_MESSAGE;
    messageContainer.appendChild(parentDocument.createElement("br"));
    messageContainer.appendChild(parentDocument.createElement("br"));

    if (restartControls) {
      messageContainer.appendChild(restartControls);
    }
  }

  function showParentStoppedPage(context) {
    try {
      context.shiny.app.runtimeState.appStopped = true;
      if (
        context.shiny.ui &&
        typeof context.shiny.ui.showStoppedPage === "function"
      ) {
        setIdleStoppedMessage(context);
        // This also removes the iframe, closing Shiny's WebSocket.
        context.shiny.ui.showStoppedPage();
        return;
      }

      var frame = context.parentWindow.document.getElementById("shinyframe");
      if (frame) {
        frame.remove();
      }
    } catch (error) {
      logWarning("Could not remove the ShinyProxy iframe.", error);
    }
  }

  function closeCoordinatedFrame() {
    if (closing) {
      return;
    }

    closing = true;
    enabled = false;
    window.clearTimeout(expiryTimer);
    window.clearTimeout(pendingStorageWriteTimer);

    var context = getProxyContext();
    if (context && context.id === proxyId) {
      showParentStoppedPage(context);
    }
  }

  function delay(milliseconds) {
    return new Promise(function (resolve) {
      window.setTimeout(resolve, milliseconds);
    });
  }

  async function requestProxyStop(context) {
    // Prepare the hidden native stopped page before requesting the stop.
    // ShinyProxy may otherwise remove this iframe as soon as its WebSocket
    // closes, preventing this script from customizing the final message.
    setIdleStoppedMessage(context);
    markParentAsStopping(context);

    var accepted = false;
    for (var attempt = 0; attempt < STOP_RETRY_DELAYS_MS.length; attempt += 1) {
      if (STOP_RETRY_DELAYS_MS[attempt] > 0) {
        await delay(STOP_RETRY_DELAYS_MS[attempt]);
      }

      // Re-read the parent state before every attempt. This prevents a stale
      // iframe from ever targeting a newly created proxy.
      var currentContext = getProxyContext();
      if (!currentContext || currentContext.id !== proxyId) {
        break;
      }

      try {
        accepted = await currentContext.shiny.api.changeProxyStatus(
          proxyId,
          "Stopping"
        );
      } catch (error) {
        accepted = false;
        logWarning("ShinyProxy stop request failed; retrying.", error);
      }

      if (accepted) {
        context = currentContext;
        break;
      }
    }

    if (
      accepted &&
      context.shiny.api &&
      typeof context.shiny.api.waitForStatusChange === "function"
    ) {
      try {
        var statusResult = await Promise.race([
          context.shiny.api.waitForStatusChange(proxyId),
          delay(STATUS_WAIT_LIMIT_MS)
        ]);
        if (statusResult) {
          context.shiny.app.runtimeState.proxy = statusResult;
        }
      } catch (error) {
        logWarning(
          "Could not confirm that ShinyProxy finished stopping the seat.",
          error
        );
      }
    }

    // Also used after failed retries: removing all coordinated frames stops
    // heartbeats so ShinyProxy's heartbeat-timeout can release the seat.
    showParentStoppedPage(context);
  }

  function beginStop() {
    if (!enabled || closing) {
      return;
    }

    var context = getProxyContext();
    if (!context || context.id !== proxyId) {
      disableTimeout("The current ShinyProxy proxy could not be verified.");
      return;
    }

    if (stopHasBeenRequested()) {
      closeCoordinatedFrame();
      return;
    }

    var stopToken =
      Date.now() +
      ":" +
      Math.random().toString(36).slice(2);

    if (!writeStorage(stopRequestKey, stopToken)) {
      return;
    }

    closing = true;
    enabled = false;
    window.clearTimeout(expiryTimer);
    window.clearTimeout(pendingStorageWriteTimer);
    requestProxyStop(context);
  }

  function checkForInactivity() {
    expiryTimer = null;

    if (!enabled || closing) {
      return;
    }

    if (stopHasBeenRequested()) {
      closeCoordinatedFrame();
      return;
    }

    var sharedActivity = readStoredTimestamp(lastActivityKey);
    if (!enabled) {
      return;
    }

    var latestActivity = Math.max(
      lastObservedActivity,
      sharedActivity === null ? 0 : sharedActivity
    );
    var inactiveFor = Date.now() - latestActivity;

    if (inactiveFor >= timeoutMs) {
      beginStop();
    } else {
      scheduleExpiry(latestActivity);
    }
  }

  function onStorage(event) {
    if (!enabled || event.storageArea !== window.localStorage) {
      return;
    }

    if (event.key === lastActivityKey && event.newValue !== null) {
      var activityTimestamp = Number(event.newValue);
      if (Number.isFinite(activityTimestamp) && activityTimestamp > 0) {
        scheduleExpiry(Math.max(lastObservedActivity, activityTimestamp));
      }
      return;
    }

    if (event.key === stopRequestKey && event.newValue !== null) {
      closeCoordinatedFrame();
    }
  }

  function addActivityListeners() {
    var documentEvents = [
      "click",
      "pointerdown",
      "pointermove",
      "mousemove",
      "keydown",
      "input",
      "change",
      "submit",
      "scroll",
      "wheel",
      "touchstart",
      "touchmove"
    ];

    documentEvents.forEach(function (eventName) {
      document.addEventListener(eventName, recordActivity, {
        capture: true,
        passive: true
      });
    });

    window.addEventListener("focus", recordActivity, true);
    document.addEventListener(
      "visibilitychange",
      function (event) {
        if (!document.hidden) {
          recordActivity(event);
        }
      },
      true
    );
    window.addEventListener("storage", onStorage);
  }

  function initialize() {
    if (enabled || closing) {
      return;
    }

    var context = getProxyContext();
    if (!context) {
      // Running POSTRE directly (without the ShinyProxy parent) is supported:
      // in that case this feature deliberately remains inactive.
      return;
    }

    var configuredTimeout = readTimeoutMs();
    if (!storageIsAvailable()) {
      return;
    }

    proxyId = context.id;
    timeoutMs = configuredTimeout;
    lastActivityKey = STORAGE_PREFIX + proxyId + LAST_ACTIVITY_SUFFIX;
    stopRequestKey = STORAGE_PREFIX + proxyId + STOP_REQUEST_SUFFIX;

    if (stopHasBeenRequested()) {
      closeCoordinatedFrame();
      return;
    }

    enabled = true;
    addActivityListeners();

    // Opening or reconnecting the app is itself a user action and starts a
    // fresh shared inactivity window.
    lastObservedActivity = Date.now();
    lastStoredActivity = 0;
    persistLatestActivity();
  }

  // Shiny emits this through jQuery. The load fallback also makes startup
  // robust if the event fired before this script was registered.
  if (window.jQuery) {
    window.jQuery(document).one("shiny:connected.postreIdle", initialize);
  }
  window.addEventListener("load", initialize, { once: true });
})();
